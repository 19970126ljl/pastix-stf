#ifndef restrict
#define restrict __restrict__
#endif
#ifndef pastix_yield
#define pastix_yield() do {} while (0)
#endif
#ifndef pastix_imin
#define pastix_imin(_a_, _b_) (((_a_) < (_b_)) ? (_a_) : (_b_))
#endif

#include "pastix.h"
#if !defined(PASTIX_WITH_MPI)
#include "nompi.h"
#endif
#include "sys/atomic.h"
#include "kernels/queue.h"
#include "kernels/pastix_lowrank.h"
struct symbol_matrix_s;
typedef struct symbol_matrix_s symbol_matrix_t;
struct isched_s;
typedef struct isched_s isched_t;
#include "blend/solver.h"

/* Pull in the full pastix_data_t definition so we can attach the persistent */
/* CUDASTF runtime on pastix_data->cudastf. isched_barrier.h has an unpaired */
/* END_C_DECLS in its always-taken branch that triggers a stray '}' in C++   */
/* once spm/config.h's C++ BEGIN_C_DECLS / END_C_DECLS macros are active. We */
/* neutralize both macros for the duration of this include — pastixdata.h's */
/* transitive headers only declare types, no function symbols whose linkage  */
/* this TU would need to match.                                              */
#undef BEGIN_C_DECLS
#undef END_C_DECLS
#define BEGIN_C_DECLS
#define END_C_DECLS
#include "common/pastixdata.h"

#include "cudastf/pastix_cudastf_internal.h"

#include <cuda/experimental/stf.cuh>

#include <cublas_v2.h>

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>

extern "C" int cpucblk_dpotrfsp1d_potrf( SolverMatrix *solvmtx,
                                           SolverCblk   *cblk,
                                           void         *dataL );
extern "C" int cpucblk_dpotrfsp1d_panel( SolverMatrix *solvmtx,
                                           SolverCblk   *cblk,
                                           void         *dataL );
extern "C" pastix_fixdbl_t cpucblk_dgemmsp( pastix_coefside_t  sideA,
                                              pastix_trans_t     trans,
                                              const SolverCblk  *cblk,
                                              const SolverBlok  *blok,
                                              SolverCblk        *fcblk,
                                              const void        *A,
                                              const void        *B,
                                              void              *C,
                                              void              *work,
                                              pastix_int_t       lwork,
                                              const pastix_lr_t *lowrank );
extern "C" pastix_fixdbl_t cpublok_dgemmsp( pastix_trans_t     trans,
                                              const SolverCblk  *cblk,
                                              SolverCblk        *fcblk,
                                              pastix_int_t       blok_mk,
                                              pastix_int_t       blok_nk,
                                              pastix_int_t       blok_mn,
                                              const void        *A,
                                              const void        *B,
                                              void              *C,
                                              const pastix_lr_t *lowrank );
extern "C" pastix_fixdbl_t cpublok_dtrsmsp( pastix_side_t      side,
                                              pastix_uplo_t      uplo,
                                              pastix_trans_t     trans,
                                              pastix_diag_t      diag,
                                              const SolverCblk  *cblk,
                                              pastix_int_t       blok_m,
                                              const void        *A,
                                              void              *C,
                                              const pastix_lr_t *lowrank );
extern "C" pastix_fixdbl_t gpucblk_dgemmsp( pastix_coefside_t  sideA,
                                             pastix_trans_t     trans,
                                             const SolverCblk  *cblk,
                                             const SolverBlok  *blok,
                                             SolverCblk        *fcblk,
                                             const double      *A,
                                             const double      *B,
                                             double            *C,
                                             const pastix_lr_t *lowrank,
                                             cudaStream_t       stream );
extern "C" pastix_fixdbl_t gpublok_dgemmsp( pastix_trans_t     trans,
                                             const SolverCblk  *cblk,
                                             SolverCblk        *fcblk,
                                             pastix_int_t       blok_mk,
                                             pastix_int_t       blok_nk,
                                             pastix_int_t       blok_mn,
                                             const void        *A,
                                             const void        *B,
                                             void              *C,
                                             const pastix_lr_t *lowrank,
                                             cudaStream_t       stream );
extern "C" pastix_fixdbl_t gpublok_dtrsmsp( pastix_side_t      side,
                                             pastix_uplo_t      uplo,
                                             pastix_trans_t     trans,
                                             pastix_diag_t      diag,
                                             const SolverCblk  *cblk,
                                             pastix_int_t       blok_m,
                                             const void        *A,
                                             void              *C,
                                             const pastix_lr_t *lowrank,
                                             cudaStream_t       stream );

using namespace cuda::experimental::stf;

namespace {
using cblk_data_handle = logical_data<slice<double>>;

struct cblk_data_key {
    const SolverCblk *cblk;
    int side;
    int offset;
    int nbblok;

    bool operator==( const cblk_data_key& other ) const
    {
        return ( cblk == other.cblk ) && ( side == other.side ) &&
               ( offset == other.offset ) && ( nbblok == other.nbblok );
    }
};

struct cblk_data_key_hash {
    std::size_t operator()( const cblk_data_key& key ) const
    {
        std::size_t h = std::hash<const void *>{}( key.cblk );
        h ^= std::hash<int>{}( key.side ) + 0x9e3779b97f4a7c15ull + ( h << 6 ) + ( h >> 2 );
        h ^= std::hash<int>{}( key.offset ) + 0x9e3779b97f4a7c15ull + ( h << 6 ) + ( h >> 2 );
        h ^= std::hash<int>{}( key.nbblok ) + 0x9e3779b97f4a7c15ull + ( h << 6 ) + ( h >> 2 );
        return h;
    }
};

struct cblk_partition_child {
    int offset;
    int nbblok;
};

struct cblk_child_state {
    cblk_data_handle handle;
    int offset;
    int nbblok;
    std::size_t element_count;
    bool packed;
    bool dirty;
    bool host_current;
    bool prefetched_device;
    int preferred_device;

    cblk_child_state( cblk_data_handle&& handle_,
                      int offset_,
                      int nbblok_,
                      std::size_t element_count_ )
        : handle( std::move( handle_ ) )
        , offset( offset_ )
        , nbblok( nbblok_ )
        , element_count( element_count_ )
        , packed( false )
        , dirty( false )
        , host_current( false )
        , prefetched_device( false )
        , preferred_device( -1 )
    {
    }
};

struct pastix_cudastf_runtime {
    context ctx;
};

struct replay_task_session {
    context      &ctx;
    SolverMatrix *solvmtx;
    std::unordered_map<cblk_data_key, cblk_data_handle, cblk_data_key_hash> parent_handles;
    std::unordered_map<cblk_data_key, cblk_child_state, cblk_data_key_hash> child_handles;

    replay_task_session( context &ctx_, SolverMatrix *solvmtx_ )
        : ctx( ctx_ )
        , solvmtx( solvmtx_ )
    {
    }

    static cblk_partition_child diag_child()
    {
        return { 0, 1 };
    }

    static cblk_partition_child grouped_child( const SolverCblk *cblk,
                                               const SolverBlok *blok )
    {
        const SolverBlok *first = blok;
        while ( ( first > cblk->fblokptr ) &&
                ( first[-1].fcblknm == first[0].fcblknm ) &&
                ( first[-1].lcblknm == first[0].lcblknm ) )
        {
            first--;
        }

        const SolverBlok *last = first;
        while ( ( last + 1 < cblk[1].fblokptr ) &&
                ( last[0].fcblknm == last[1].fcblknm ) &&
                ( last[0].lcblknm == last[1].lcblknm ) )
        {
            last++;
        }
        return {
            static_cast<int>( first - cblk->fblokptr ),
            static_cast<int>( last - first + 1 )
        };
    }

    static std::size_t child_element_count( const SolverCblk *cblk,
                                            int               offset,
                                            int               nbblok )
    {
        SolverBlok *first = cblk->fblokptr + offset;
        SolverBlok *end = first + nbblok;

        if ( end->coefind != 0 ) {
            return static_cast<std::size_t>( end->coefind - first->coefind );
        }

        pastix_int_t nbrow = 0;
        for ( SolverBlok *blok = first; blok < end; ++blok ) {
            nbrow += blok_rownbr( blok );
        }
        return static_cast<std::size_t>( nbrow ) *
               static_cast<std::size_t>( cblk_colnbr( cblk ) );
    }

    static std::size_t child_local_offset( const SolverCblk         *cblk,
                                           const cblk_partition_child child,
                                           const SolverBlok         *blok )
    {
        return static_cast<std::size_t>( blok->coefind - ( cblk->fblokptr + child.offset )->coefind );
    }

    cblk_data_handle& get_cblk_handle( const SolverCblk *cblk, int side )
    {
        const int full_nbblok = static_cast<int>( cblk[1].fblokptr - cblk->fblokptr );
        cblk_data_key key{ cblk, side, 0, full_nbblok };
        auto it = parent_handles.find( key );
        if ( it != parent_handles.end() ) {
            return it->second;
        }

        double *base = static_cast<double *>( cblk_getdata( cblk, static_cast<pastix_coefside_t>( side ) ) );
        _CCCL_ASSERT( base != nullptr, "CUDASTF cblk data cannot be null" );
        std::size_t element_count = child_element_count( cblk, 0, full_nbblok );

        auto handle = ctx.logical_data( make_slice( base, element_count ) );
        handle.set_symbol( std::string( "cblk_" ) + std::to_string( cblk->gcblknum ) +
                           "_" + ( side == PastixUCoef ? "u" : "l" ) );
        auto inserted = parent_handles.emplace( key, std::move( handle ) );
        return inserted.first->second;
    }

    cblk_child_state& get_cblk_child_state( const SolverCblk *cblk,
                                            int               side,
                                            cblk_partition_child child )
    {
        cblk_data_key key{ cblk, side, child.offset, child.nbblok };
        auto it = child_handles.find( key );
        if ( it != child_handles.end() ) {
            return it->second;
        }

        std::size_t element_count = child_element_count( cblk, child.offset, child.nbblok );
        auto handle = ctx.logical_data( shape_of<slice<double>>( element_count ) );
        handle.set_symbol( std::string( "child_" ) + std::to_string( cblk->gcblknum ) +
                           "_" + ( side == PastixUCoef ? "u" : "l" ) +
                           "_" + std::to_string( child.offset ) +
                           "_" + std::to_string( child.nbblok ) );
        auto inserted = child_handles.emplace( key,
                                               cblk_child_state( std::move( handle ),
                                                                 child.offset,
                                                                 child.nbblok,
                                                                 element_count ) );
        return inserted.first->second;
    }

    cblk_data_handle& get_cblk_child_handle( const SolverCblk *cblk,
                                             int               side,
                                             cblk_partition_child child )
    {
        return get_cblk_child_state( cblk, side, child ).handle;
    }

    void ensure_child_packed_on_host( const SolverCblk *cblk,
                                      int               side,
                                      cblk_partition_child child )
    {
        cblk_child_state& child_state = get_cblk_child_state( cblk, side, child );
        if ( !child_state.packed ) {
            auto& parent = get_cblk_handle( cblk, side );
            auto t = ctx.host_launch( parent.read( data_place::host() ),
                                      child_state.handle.write( data_place::host() ) );
            t.set_symbol( std::string( "pack_child_host_" ) + std::to_string( cblk->gcblknum ) +
                          "_" + std::to_string( child.offset ) +
                          "_" + std::to_string( child.nbblok ) );
            t->*[cblk, child]( auto parent_data, auto child_data ) {
                std::memcpy( child_data.data_handle(),
                             parent_data.data_handle() + ( cblk->fblokptr + child.offset )->coefind,
                             child_element_count( cblk, child.offset, child.nbblok ) * sizeof(double) );
            };
            child_state.packed = true;
        }
        child_state.host_current = true;
    }

    void ensure_child_packed_on_device( const SolverCblk *cblk,
                                        int               side,
                                        cblk_partition_child child,
                                        int               device_id )
    {
        cblk_child_state& child_state = get_cblk_child_state( cblk, side, child );
        if ( !child_state.packed ) {
            auto& parent = get_cblk_handle( cblk, side );
            auto t = ctx.task( exec_place::device( device_id ),
                               parent.read( data_place::device( device_id ) ),
                               child_state.handle.write( data_place::device( device_id ) ) );
            t.set_symbol( std::string( "pack_child_device_" ) + std::to_string( cblk->gcblknum ) +
                          "_" + std::to_string( child.offset ) +
                          "_" + std::to_string( child.nbblok ) +
                          "_" + std::to_string( device_id ) );
            t->*[cblk, child]( cudaStream_t stream, auto parent_data, auto child_data ) {
                std::size_t element_count = child_element_count( cblk, child.offset, child.nbblok );
                cuda_safe_call( cudaMemcpyAsync( child_data.data_handle(),
                                                 parent_data.data_handle() + ( cblk->fblokptr + child.offset )->coefind,
                                                 element_count * sizeof(double),
                                                 cudaMemcpyDeviceToDevice,
                                                 stream ) );
            };
            child_state.packed = true;
        }
        child_state.prefetched_device = true;
        child_state.preferred_device = device_id;
    }

    void mark_child_dirty( const SolverCblk *cblk,
                           int               side,
                           cblk_partition_child child,
                           bool              host_current )
    {
        cblk_child_state& child_state = get_cblk_child_state( cblk, side, child );
        child_state.packed = true;
        child_state.dirty = true;
        child_state.host_current = host_current;
        if ( host_current ) {
            child_state.prefetched_device = false;
            child_state.preferred_device = -1;
        }
    }

    void flush_dirty_children_to_parent()
    {
        for ( auto& [key, child_state] : child_handles ) {
            if ( !child_state.dirty ) {
                continue;
            }
            auto& parent = get_cblk_handle( key.cblk, key.side );
            auto t = ctx.host_launch( child_state.handle.read( data_place::host() ),
                                      parent.rw( data_place::host() ) );
            t.set_symbol( std::string( "flush_child_host_" ) + std::to_string( key.cblk->gcblknum ) +
                          "_" + std::to_string( key.offset ) +
                          "_" + std::to_string( key.nbblok ) );
            t->*[cblk = key.cblk,
                 child = cblk_partition_child{ key.offset, key.nbblok }]( auto child_data, auto parent_data ) {
                std::memcpy( parent_data.data_handle() + ( cblk->fblokptr + child.offset )->coefind,
                             child_data.data_handle(),
                             child_element_count( cblk, child.offset, child.nbblok ) * sizeof(double) );
            };
            child_state.dirty = false;
        }
    }
};

std::unique_ptr<replay_task_session> current_session;

struct cublas_handle_key {
    int device_id;
    cudaStream_t stream;

    bool operator==( const cublas_handle_key& other ) const
    {
        return ( device_id == other.device_id ) && ( stream == other.stream );
    }
};

struct cublas_handle_key_hash {
    std::size_t operator()( const cublas_handle_key& key ) const
    {
        std::size_t h0 = std::hash<int>{}( key.device_id );
        std::size_t h1 = std::hash<uintptr_t>{}( (uintptr_t)key.stream );
        return h0 ^ ( h1 + 0x9e3779b97f4a7c15ull + ( h0 << 6 ) + ( h0 >> 2 ) );
    }
};

std::unordered_map<cublas_handle_key, cublasHandle_t, cublas_handle_key_hash> cublas_handles;
std::mutex cublas_handles_mutex;

cublasHandle_t& get_cublas_handle( int device_id, cudaStream_t stream )
{
    cublas_handle_key key{ device_id, stream };
    std::lock_guard<std::mutex> lock( cublas_handles_mutex );
    cublasHandle_t& handle = cublas_handles[key];
    if ( handle == cublasHandle_t() ) {
        cuda_safe_call( cublasCreate( &handle ) );
        cuda_safe_call( cublasSetStream( handle, stream ) );
    }
    return handle;
}

const char *codelet_name( int codelet_id )
{
    static const char *names[] = {
        "cblk_gemmsp",
        "blok_gemmsp",
        "blok_trsmsp",
        "cblk_potrfsp",
        "blok_potrfsp",
        "cblk_getrfsp",
        "blok_getrfsp",
        "cblk_sytrfsp",
        "blok_sytrfsp",
        "cblk_hetrfsp",
        "blok_hetrfsp",
        "cblk_pxtrfsp",
        "blok_pxtrfsp",
        "cblk_add",
        "blok_add",
        "blok_scalo"
    };

    if ( codelet_id < 0 || codelet_id >= PASTIX_CL_COUNT ) {
        return "unknown";
    }
    return names[codelet_id];
}

std::string make_symbol( int codelet_id,
                         long long k0,
                         long long k1,
                         long long k2 )
{
    return std::string( "replay_" ) + codelet_name( codelet_id ) +
           "_" + std::to_string( k0 ) +
           "_" + std::to_string( k1 ) +
           "_" + std::to_string( k2 );
}

void cpu_cblk_dgemmsp( const pastix_lr_t *lowrank,
                       const SolverCblk  *cblk,
                       const SolverBlok  *blok,
                       SolverCblk        *fcblk,
                       pastix_coefside_t  sideA,
                       pastix_trans_t     trans,
                       const double      *A,
                       const double      *B,
                       double            *C )
{
    cpucblk_dgemmsp( sideA,
                     trans,
                     cblk,
                     blok,
                     fcblk,
                     A,
                     B,
                     C,
                     nullptr,
                     0,
                     lowrank );
}

void cpu_blok_dgemmsp( const pastix_lr_t *lowrank,
                       SolverCblk        *cblk,
                       SolverCblk        *fcblk,
                       pastix_int_t       blok_mk,
                       pastix_int_t       blok_nk,
                       pastix_int_t       blok_mn,
                       pastix_trans_t     trans,
                       const double      *A,
                       const double      *B,
                       double            *C )
{
    cpublok_dgemmsp( trans,
                     cblk,
                     fcblk,
                     blok_mk,
                     blok_nk,
                     blok_mn,
                     A,
                     B,
                     C,
                     lowrank );
}

void cpu_blok_dtrsmsp( const pastix_lr_t *lowrank,
                       const SolverCblk  *cblk,
                       pastix_int_t       blok_m,
                       pastix_side_t      side,
                       pastix_uplo_t      uplo,
                       pastix_trans_t     trans,
                       pastix_diag_t      diag,
                       const double      *A,
                       double            *C )
{
    cpublok_dtrsmsp( side,
                     uplo,
                     trans,
                     diag,
                     cblk,
                     blok_m,
                     A,
                     C,
                     lowrank );
}
} // namespace

extern "C" void
pastix_cudastf_task_skeleton_begin_device( pastix_data_t *pastix_data,
                                           SolverMatrix  *solvmtx,
                                           int            device_id )
{
    (void)device_id;

    /* The persistent CUDASTF runtime is normally created up front by      */
    /* pastixInitWithAffinity (common/api.c) when IPARM_SCHEDULER ==        */
    /* PastixSchedCUDASTF. Tests that bypass that path (e.g. the cudastf    */
    /* operator/dag validators, which use PastixSchedSequential and call    */
    /* this entry point directly) need a lazy bring-up here. Either way    */
    /* the ctx is torn down by pastix_cudastf_finalize on pastixFinalize. */
    if ( pastix_data == nullptr ) {
        current_session.reset();
        return;
    }
    if ( pastix_data->cudastf == nullptr ) {
        /* Lazy bring-up; equivalent to pastix_cudastf_init (defined below). */
        pastix_data->cudastf = new pastix_cudastf_runtime();
    }

    auto *rt = static_cast<pastix_cudastf_runtime *>( pastix_data->cudastf );
    current_session = std::make_unique<replay_task_session>( rt->ctx, solvmtx );
}

extern "C" void
pastix_cudastf_replay_task_skeleton_begin( pastix_data_t *pastix_data,
                                           SolverMatrix  *solvmtx )
{
    if ( !pastix_cudastf_replay_enabled() ) {
        return;
    }
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
}

extern "C" void
pastix_cudastf_replay_task_skeleton_submit( int codelet_id,
                                            long long k0,
                                            long long k1,
                                            long long k2 )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( pastix_task_key_make( codelet_id, k0, k1, k2 ), &entry ) ) {
        return;
    }

    auto t = current_session->ctx.task( exec_place::device( entry.device_id ) );
    t.set_symbol( make_symbol( codelet_id, k0, k1, k2 ) );
    t->*[expected_device = entry.device_id, codelet_id]( cudaStream_t stream ) {
        int current_device = -1;
        cuda_safe_call( cudaGetDevice( &current_device ) );
        _CCCL_ASSERT( current_device == expected_device, "Replay placement selected the wrong CUDA device" );

        if ( codelet_id == PASTIX_CL_CBLK_GEMMSP ||
             codelet_id == PASTIX_CL_BLOK_GEMMSP ||
             codelet_id == PASTIX_CL_BLOK_TRSMSP )
        {
            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;
        }
    };

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: task skeleton placed key=(%d,%lld,%lld,%lld) on device=%d\n",
                 codelet_id, k0, k1, k2, entry.device_id );
    }
}

extern "C" void
pastix_cudastf_task_cblk_dpotrfsp( SolverCblk *cblk )
{
    if ( current_session == nullptr ) {
        return;
    }

    auto& L = current_session->get_cblk_handle( cblk, PastixLCoef );
    auto t = current_session->ctx.host_launch( L.rw( data_place::host() ) );
    t.set_symbol( std::string( "panel_cblk_potrf_" ) + std::to_string( cblk->gcblknum ) );
    t->*[solvmtx = current_session->solvmtx, cblk]( auto L_data ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            void *expected = cblk_getdata( cblk, PastixLCoef );
            fprintf( stderr,
                     "panel cblk=%ld: handle=%p expected=%p match=%d\n",
                     (long)cblk->gcblknum,
                     (void *)L_data.data_handle(),
                     expected,
                     L_data.data_handle() == expected );
        }
        cpucblk_dpotrfsp1d_panel( solvmtx, cblk, L_data.data_handle() );
    };
}

extern "C" void
pastix_cudastf_task_blok_dpotrfsp( SolverCblk *cblk )
{
    pastix_cudastf_task_cblk_dpotrfsp( cblk );
}

extern "C" void
pastix_cudastf_task_diag_dpotrfsp( SolverCblk *cblk )
{
    if ( current_session == nullptr ) {
        return;
    }

    auto child = replay_task_session::diag_child();
    current_session->ensure_child_packed_on_host( cblk, PastixLCoef, child );
    auto& L = current_session->get_cblk_child_handle( cblk, PastixLCoef, child );
    auto t = current_session->ctx.host_launch( L.rw( data_place::host() ) );
    t.set_symbol( std::string( "diag_blok_potrf_" ) + std::to_string( cblk->gcblknum ) );
    t->*[solvmtx = current_session->solvmtx, cblk]( auto L_data ) {
        cpucblk_dpotrfsp1d_potrf( solvmtx, cblk, L_data.data_handle() );
    };
    current_session->mark_child_dirty( cblk, PastixLCoef, child, true );
}

extern "C" void
pastix_cudastf_task_cblk_dgemmsp_device( int              device_id,
                                         const SolverCblk *cblk,
                                         const SolverBlok *blok,
                                         SolverCblk       *fcblk,
                                         int              sideA,
                                         int              sideB,
                                         int              trans,
                                         int              execute_kernel )
{
    if ( current_session == nullptr ) {
        return;
    }

    auto& A = current_session->get_cblk_handle( cblk, sideA );
    auto& B = current_session->get_cblk_handle( cblk, sideB );
    auto& C = current_session->get_cblk_handle( fcblk, sideA );
    const bool ab_alias = ( &A == &B );
    const std::string symbol = std::string( "cblk_dgemmsp_" ) + std::to_string( cblk->gcblknum ) +
                               "_" + std::to_string( fcblk->gcblknum );
    if ( ab_alias ) {
        auto t = current_session->ctx.task( exec_place::device( device_id ),
                                            A.read(),
                                            C.rw() );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             blok,
             fcblk,
             lowrank = &current_session->solvmtx->lowrank,
             sideA = static_cast<pastix_coefside_t>( sideA ),
             trans = static_cast<pastix_trans_t>( trans ),
             execute_kernel]( cudaStream_t stream, auto A_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;

            if ( execute_kernel ) {
                gpucblk_dgemmsp( sideA,
                                 trans,
                                 cblk,
                                 blok,
                                 fcblk,
                                 A_data.data_handle(),
                                 A_data.data_handle(),
                                 C_data.data_handle(),
                                 lowrank,
                                 stream );
            }
        };
    }
    else {
        auto t = current_session->ctx.task( exec_place::device( device_id ),
                                            A.read(),
                                            B.read(),
                                            C.rw() );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             blok,
             fcblk,
             lowrank = &current_session->solvmtx->lowrank,
             sideA = static_cast<pastix_coefside_t>( sideA ),
             trans = static_cast<pastix_trans_t>( trans ),
             execute_kernel]( cudaStream_t stream, auto A_data, auto B_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;

            if ( execute_kernel ) {
                gpucblk_dgemmsp( sideA,
                                 trans,
                                 cblk,
                                 blok,
                                 fcblk,
                                 A_data.data_handle(),
                                 B_data.data_handle(),
                                 C_data.data_handle(),
                                 lowrank,
                                 stream );
            }
        };
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: cblk_dgemmsp data task cblk=%ld blok=%ld fcblk=%ld on device=%d execute=%d\n",
                 (long)cblk->gcblknum,
                 (long)( blok - cblk->fblokptr ),
                 (long)fcblk->gcblknum,
                 device_id,
                 execute_kernel );
    }
}

extern "C" void
pastix_cudastf_replay_task_cblk_dgemmsp( pastix_task_key_t  key,
                                         const SolverCblk *cblk,
                                         const SolverBlok *blok,
                                         SolverCblk       *fcblk,
                                         int              sideA,
                                         int              sideB,
                                         int              trans,
                                         int              execute_kernel )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( key, &entry ) ) {
        return;
    }

    if ( entry.arch == PastixCudastfReplayArchCPU ) {
        auto& A = current_session->get_cblk_handle( cblk, sideA );
        auto& B = current_session->get_cblk_handle( cblk, sideB );
        auto& C = current_session->get_cblk_handle( fcblk, sideA );
        const bool ab_alias = ( &A == &B );
        const std::string symbol = std::string( "replay_host_cblk_dgemmsp_" ) +
                                   std::to_string( cblk->gcblknum ) +
                                   "_" + std::to_string( fcblk->gcblknum );
        const pastix_lr_t *lowrank = &current_session->solvmtx->lowrank;
        if ( ab_alias ) {
            auto t = current_session->ctx.host_launch( A.read(),
                                                       C.rw() );
            t.set_symbol( symbol );
            t->*[lowrank,
                 cblk,
                 blok,
                 fcblk,
                 sideA = static_cast<pastix_coefside_t>( sideA ),
                 trans = static_cast<pastix_trans_t>( trans )]( auto A_data, auto C_data ) {
                cpu_cblk_dgemmsp( lowrank,
                                  cblk,
                                  blok,
                                  fcblk,
                                  sideA,
                                  trans,
                                  A_data.data_handle(),
                                  A_data.data_handle(),
                                  C_data.data_handle() );
            };
        }
        else {
            auto t = current_session->ctx.host_launch( A.read(),
                                                       B.read(),
                                                       C.rw() );
            t.set_symbol( symbol );
            t->*[lowrank,
                 cblk,
                 blok,
                 fcblk,
                 sideA = static_cast<pastix_coefside_t>( sideA ),
                 trans = static_cast<pastix_trans_t>( trans )]( auto A_data, auto B_data, auto C_data ) {
                cpu_cblk_dgemmsp( lowrank,
                                  cblk,
                                  blok,
                                  fcblk,
                                  sideA,
                                  trans,
                                  A_data.data_handle(),
                                  B_data.data_handle(),
                                  C_data.data_handle() );
            };
        }
        }
    else {
        pastix_cudastf_task_cblk_dgemmsp_device( entry.device_id,
                                                 cblk,
                                                 blok,
                                                 fcblk,
                                                 sideA,
                                                 sideB,
                                                 trans,
                                                 execute_kernel );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: replay cblk_dgemmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d execute=%d\n",
                 key.codelet_id,
                 (long long)key.k0,
                 (long long)key.k1,
                 (long long)key.k2,
                 entry.arch,
                 entry.device_id,
                 execute_kernel );
    }
}

extern "C" void
pastix_cudastf_task_blok_dgemmsp_device( int              device_id,
                                         SolverCblk       *cblk,
                                         SolverCblk       *fcblk,
                                         const SolverBlok *blokA,
                                         const SolverBlok *blokB,
                                         const SolverBlok *blokC,
                                         int              sideA,
                                         int              sideB,
                                         int              trans,
                                         int              execute_kernel )
{
    if ( current_session == nullptr ) {
        return;
    }

    auto childA = replay_task_session::grouped_child( cblk, blokA );
    auto childB = replay_task_session::grouped_child( cblk, blokB );
    auto childC = replay_task_session::grouped_child( fcblk, blokC );
    current_session->ensure_child_packed_on_device( cblk, sideA, childA, device_id );
    current_session->ensure_child_packed_on_device( cblk, sideB, childB, device_id );
    current_session->ensure_child_packed_on_device( fcblk, sideA, childC, device_id );
    auto& A = current_session->get_cblk_child_handle( cblk, sideA, childA );
    auto& B = current_session->get_cblk_child_handle( cblk, sideB, childB );
    auto& C = current_session->get_cblk_child_handle( fcblk, sideA, childC );
    pastix_int_t blok_mk = static_cast<pastix_int_t>( blokA - cblk->fblokptr );
    pastix_int_t blok_nk = static_cast<pastix_int_t>( blokB - cblk->fblokptr );
    pastix_int_t blok_mn = static_cast<pastix_int_t>( blokC - fcblk->fblokptr );
    const bool ab_alias = ( ( childA.offset == childB.offset ) &&
                            ( childA.nbblok == childB.nbblok ) &&
                            ( sideA == sideB ) );
    const std::string symbol = std::string( "blok_dgemmsp_" ) + std::to_string( cblk->gcblknum ) +
                               "_" + std::to_string( fcblk->gcblknum );
    if ( ab_alias ) {
        auto t = current_session->ctx.task( exec_place::device( device_id ),
                                            A.read( data_place::device( device_id ) ),
                                            C.rw( data_place::device( device_id ) ) );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             fcblk,
             blokA,
             blokB,
             blokC,
             lowrank = &current_session->solvmtx->lowrank,
             childA,
             childB,
             childC,
             blok_mk,
             blok_nk,
             blok_mn,
             trans = static_cast<pastix_trans_t>( trans ),
             execute_kernel]( cudaStream_t stream, auto A_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;

            if ( execute_kernel ) {
                const double *Aptr = A_data.data_handle() + replay_task_session::child_local_offset( cblk, childA, blokA );
                const double *Bptr = A_data.data_handle() + replay_task_session::child_local_offset( cblk, childB, blokB );
                double *Cptr = C_data.data_handle() + replay_task_session::child_local_offset( fcblk, childC, blokC );
                gpublok_dgemmsp( trans,
                                 cblk,
                                 fcblk,
                                 blok_mk,
                                 blok_nk,
                                 blok_mn,
                                 Aptr,
                                 Bptr,
                                 Cptr,
                                 lowrank,
                                 stream );
            }
        };
    }
    else {
        auto t = current_session->ctx.task( exec_place::device( device_id ),
                                            A.read( data_place::device( device_id ) ),
                                            B.read( data_place::device( device_id ) ),
                                            C.rw( data_place::device( device_id ) ) );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             fcblk,
             blokA,
             blokB,
             blokC,
             lowrank = &current_session->solvmtx->lowrank,
             childA,
             childB,
             childC,
             blok_mk,
             blok_nk,
             blok_mn,
             trans = static_cast<pastix_trans_t>( trans ),
             execute_kernel]( cudaStream_t stream, auto A_data, auto B_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;

            if ( execute_kernel ) {
                const double *Aptr = A_data.data_handle() + replay_task_session::child_local_offset( cblk, childA, blokA );
                const double *Bptr = B_data.data_handle() + replay_task_session::child_local_offset( cblk, childB, blokB );
                double *Cptr = C_data.data_handle() + replay_task_session::child_local_offset( fcblk, childC, blokC );
                gpublok_dgemmsp( trans,
                                 cblk,
                                 fcblk,
                                 blok_mk,
                                 blok_nk,
                                 blok_mn,
                                 Aptr,
                                 Bptr,
                                 Cptr,
                                 lowrank,
                                 stream );
            }
        };
    }
    if ( execute_kernel ) {
        current_session->mark_child_dirty( fcblk, sideA, childC, false );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: blok_dgemmsp data task cblk=%ld fcblk=%ld blok_mk=%ld blok_nk=%ld blok_mn=%ld on device=%d execute=%d\n",
                 (long)cblk->gcblknum,
                 (long)fcblk->gcblknum,
                 (long)blok_mk,
                 (long)blok_nk,
                 (long)blok_mn,
                 device_id,
                 execute_kernel );
    }
}

extern "C" void
pastix_cudastf_replay_task_blok_dgemmsp( pastix_task_key_t key,
                                         SolverCblk       *cblk,
                                         SolverCblk       *fcblk,
                                         const SolverBlok *blokA,
                                         const SolverBlok *blokB,
                                         const SolverBlok *blokC,
                                         int              sideA,
                                         int              sideB,
                                         int              trans,
                                         int              execute_kernel )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( key, &entry ) ) {
        return;
    }

    if ( entry.arch == PastixCudastfReplayArchCPU ) {
        auto childA = replay_task_session::grouped_child( cblk, blokA );
        auto childB = replay_task_session::grouped_child( cblk, blokB );
        auto childC = replay_task_session::grouped_child( fcblk, blokC );
        current_session->ensure_child_packed_on_host( cblk, sideA, childA );
        current_session->ensure_child_packed_on_host( cblk, sideB, childB );
        current_session->ensure_child_packed_on_host( fcblk, sideA, childC );
        auto& A = current_session->get_cblk_child_handle( cblk, sideA, childA );
        auto& B = current_session->get_cblk_child_handle( cblk, sideB, childB );
        auto& C = current_session->get_cblk_child_handle( fcblk, sideA, childC );
        const bool ab_alias = ( ( childA.offset == childB.offset ) &&
                                ( childA.nbblok == childB.nbblok ) &&
                                ( sideA == sideB ) );
        const std::string symbol = std::string( "replay_host_blok_dgemmsp_" ) +
                                   std::to_string( cblk->gcblknum ) +
                                   "_" + std::to_string( fcblk->gcblknum );
        const pastix_lr_t *lowrank = &current_session->solvmtx->lowrank;
        if ( ab_alias ) {
            auto t = current_session->ctx.host_launch( A.read( data_place::host() ),
                                                       C.rw( data_place::host() ) );
            t.set_symbol( symbol );
            t->*[lowrank,
                 cblk,
                 fcblk,
                 blokA,
                 blokB,
                 blokC,
                 childA,
                 childB,
                 childC,
                 trans = static_cast<pastix_trans_t>( trans )]( auto A_data, auto C_data ) {
                pastix_int_t blok_mk = static_cast<pastix_int_t>( blokA - cblk->fblokptr );
                pastix_int_t blok_nk = static_cast<pastix_int_t>( blokB - cblk->fblokptr );
                pastix_int_t blok_mn = static_cast<pastix_int_t>( blokC - fcblk->fblokptr );
                const double *Aptr = A_data.data_handle() + replay_task_session::child_local_offset( cblk, childA, blokA );
                const double *Bptr = A_data.data_handle() + replay_task_session::child_local_offset( cblk, childB, blokB );
                double *Cptr = C_data.data_handle() + replay_task_session::child_local_offset( fcblk, childC, blokC );
                cpu_blok_dgemmsp( lowrank, cblk, fcblk, blok_mk, blok_nk, blok_mn, trans, Aptr, Bptr, Cptr );
            };
        }
        else {
            auto t = current_session->ctx.host_launch( A.read( data_place::host() ),
                                                       B.read( data_place::host() ),
                                                       C.rw( data_place::host() ) );
            t.set_symbol( symbol );
            t->*[lowrank,
                 cblk,
                 fcblk,
                 blokA,
                 blokB,
                 blokC,
                 childA,
                 childB,
                 childC,
                 trans = static_cast<pastix_trans_t>( trans )]( auto A_data, auto B_data, auto C_data ) {
                pastix_int_t blok_mk = static_cast<pastix_int_t>( blokA - cblk->fblokptr );
                pastix_int_t blok_nk = static_cast<pastix_int_t>( blokB - cblk->fblokptr );
                pastix_int_t blok_mn = static_cast<pastix_int_t>( blokC - fcblk->fblokptr );
                const double *Aptr = A_data.data_handle() + replay_task_session::child_local_offset( cblk, childA, blokA );
                const double *Bptr = B_data.data_handle() + replay_task_session::child_local_offset( cblk, childB, blokB );
                double *Cptr = C_data.data_handle() + replay_task_session::child_local_offset( fcblk, childC, blokC );
                cpu_blok_dgemmsp( lowrank, cblk, fcblk, blok_mk, blok_nk, blok_mn, trans, Aptr, Bptr, Cptr );
            };
        }
        current_session->mark_child_dirty( fcblk, sideA, childC, true );
    }
    else {
        pastix_cudastf_task_blok_dgemmsp_device( entry.device_id,
                                                 cblk,
                                                 fcblk,
                                                 blokA,
                                                 blokB,
                                                 blokC,
                                                 sideA,
                                                 sideB,
                                                 trans,
                                                 execute_kernel );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: replay blok_dgemmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d execute=%d\n",
                 key.codelet_id,
                 (long long)key.k0,
                 (long long)key.k1,
                 (long long)key.k2,
                 entry.arch,
                 entry.device_id,
                 execute_kernel );
    }
}

extern "C" void
pastix_cudastf_task_blok_dtrsmsp_device( int              device_id,
                                         const SolverCblk *cblk,
                                         const SolverBlok *blok,
                                         int              coef,
                                         int              side,
                                         int              uplo,
                                         int              trans,
                                         int              diag,
                                         int              execute_kernel )
{
    if ( current_session == nullptr ) {
        return;
    }

    auto diag_child = replay_task_session::diag_child();
    auto group = replay_task_session::grouped_child( cblk, blok );
    current_session->ensure_child_packed_on_device( cblk, coef, diag_child, device_id );
    current_session->ensure_child_packed_on_device( cblk, coef, group, device_id );
    auto& diag_handle = current_session->get_cblk_child_handle( cblk, coef, diag_child );
    auto& target_handle = current_session->get_cblk_child_handle( cblk, coef, group );
    pastix_int_t blok_m = static_cast<pastix_int_t>( blok - cblk->fblokptr );
    auto t = current_session->ctx.task( exec_place::device( device_id ),
                                        diag_handle.read( data_place::device( device_id ) ),
                                        target_handle.rw( data_place::device( device_id ) ) );
    t.set_symbol( std::string( "blok_dtrsmsp_" ) + std::to_string( cblk->gcblknum ) +
                  "_" + std::to_string( blok_m ) );
    t->*[expected_device = device_id,
         cblk,
         blok,
         lowrank = &current_session->solvmtx->lowrank,
         group,
         blok_m,
         side = static_cast<pastix_side_t>( side ),
         uplo = static_cast<pastix_uplo_t>( uplo ),
         trans = static_cast<pastix_trans_t>( trans ),
         diag = static_cast<pastix_diag_t>( diag ),
         execute_kernel]( cudaStream_t stream, auto diag_data, auto target_data ) {
        int current_device = -1;
        cuda_safe_call( cudaGetDevice( &current_device ) );
        _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

        cublasHandle_t& handle = get_cublas_handle( current_device, stream );
        (void)handle;

        if ( execute_kernel ) {
            const double *Aptr = diag_data.data_handle();
            double *Cptr = target_data.data_handle() + replay_task_session::child_local_offset( cblk, group, blok );
            gpublok_dtrsmsp( side,
                             uplo,
                             trans,
                             diag,
                             cblk,
                             blok_m,
                             Aptr,
                             Cptr,
                             lowrank,
                             stream );
        }
    };
    if ( execute_kernel ) {
        current_session->mark_child_dirty( cblk, coef, group, false );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: blok_dtrsmsp data task cblk=%ld blok_m=%ld on device=%d execute=%d\n",
                 (long)cblk->gcblknum,
                 (long)blok_m,
                 device_id,
                 execute_kernel );
    }
}

extern "C" void
pastix_cudastf_replay_task_blok_dtrsmsp( pastix_task_key_t key,
                                         const SolverCblk *cblk,
                                         const SolverBlok *blok,
                                         int              coef,
                                         int              side,
                                         int              uplo,
                                         int              trans,
                                         int              diag,
                                         int              execute_kernel )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( key, &entry ) ) {
        return;
    }

    if ( entry.arch == PastixCudastfReplayArchCPU ) {
        auto diag_child = replay_task_session::diag_child();
        auto group = replay_task_session::grouped_child( cblk, blok );
        current_session->ensure_child_packed_on_host( cblk, coef, diag_child );
        current_session->ensure_child_packed_on_host( cblk, coef, group );
        auto& diag_handle = current_session->get_cblk_child_handle( cblk, coef, diag_child );
        auto& group_handle = current_session->get_cblk_child_handle( cblk, coef, group );
        const std::string symbol = std::string( "replay_host_blok_dtrsmsp_" ) +
                                   std::to_string( cblk->gcblknum ) +
                                   "_" + std::to_string( static_cast<pastix_int_t>( blok - cblk->fblokptr ) );
        const pastix_lr_t *lowrank = &current_session->solvmtx->lowrank;
        auto t = current_session->ctx.host_launch( diag_handle.read( data_place::host() ),
                                                   group_handle.rw( data_place::host() ) );
        t.set_symbol( symbol );
        t->*[lowrank,
             cblk,
             blok,
             group,
             side = static_cast<pastix_side_t>( side ),
             uplo = static_cast<pastix_uplo_t>( uplo ),
             trans = static_cast<pastix_trans_t>( trans ),
             diag = static_cast<pastix_diag_t>( diag )]( auto diag_data, auto group_data ) {
            pastix_int_t blok_m = static_cast<pastix_int_t>( blok - cblk->fblokptr );
            const double *Aptr = diag_data.data_handle();
            double *Cptr = group_data.data_handle() + replay_task_session::child_local_offset( cblk, group, blok );
            cpu_blok_dtrsmsp( lowrank, cblk, blok_m, side, uplo, trans, diag, Aptr, Cptr );
        };
        current_session->mark_child_dirty( cblk, coef, group, true );
    }
    else {
        pastix_cudastf_task_blok_dtrsmsp_device( entry.device_id,
                                                 cblk,
                                                 blok,
                                                 coef,
                                                 side,
                                                 uplo,
                                                 trans,
                                                 diag,
                                                 execute_kernel );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: replay blok_dtrsmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d execute=%d\n",
                 key.codelet_id,
                 (long long)key.k0,
                 (long long)key.k1,
                 (long long)key.k2,
                 entry.arch,
                 entry.device_id,
                 execute_kernel );
    }
}

extern "C" void
pastix_cudastf_task_skeleton_end( void )
{
    if ( current_session == nullptr ) {
        return;
    }
    current_session->flush_dirty_children_to_parent();
    /* Sync this numfact's submitted work without tearing down the ctx.       */
    /* ctx.finalize() is reserved for pastix_cudastf_finalize.                 */
    cuda_safe_call( cudaStreamSynchronize( current_session->ctx.fence() ) );
    current_session.reset();
}

extern "C" void
pastix_cudastf_replay_task_skeleton_end( void )
{
    pastix_cudastf_task_skeleton_end();
}

extern "C" void
pastix_cudastf_init( pastix_data_t *pastix )
{
    if ( pastix == nullptr ) {
        return;
    }
    if ( pastix->cudastf != nullptr ) {
        return;
    }
    pastix->cudastf = new pastix_cudastf_runtime();
}

extern "C" void
pastix_cudastf_finalize( pastix_data_t *pastix )
{
    if ( pastix == nullptr || pastix->cudastf == nullptr ) {
        return;
    }
    auto *rt = static_cast<pastix_cudastf_runtime *>( pastix->cudastf );

    /* Defensive: if a numfact session was still alive (shouldn't be), drop  */
    /* its references to the ctx before we tear the ctx down.                 */
    current_session.reset();

    rt->ctx.finalize();

    /* The cublas_handles cache holds streams owned by rt->ctx. Destroy the   */
    /* cublas handles together with the ctx, otherwise they would dangle if a */
    /* new pastix_data_t is initialized in the same process.                  */
    {
        std::lock_guard<std::mutex> lock( cublas_handles_mutex );
        for ( auto &kv : cublas_handles ) {
            cublasDestroy( kv.second );
        }
        cublas_handles.clear();
    }

    delete rt;
    pastix->cudastf = nullptr;
}
