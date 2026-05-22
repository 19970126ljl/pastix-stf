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
#include "cudastf/pastix_cudastf_internal.h"

#include <cuda/experimental/stf.cuh>

#include <cublas_v2.h>

#include <cstdint>
#include <cstdlib>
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

struct replay_task_session {
    context ctx;
    SolverMatrix *solvmtx;
    std::unordered_map<cblk_data_key, cblk_data_handle, cblk_data_key_hash> cblk_handles;

    explicit replay_task_session( SolverMatrix *solvmtx_ )
        : ctx()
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
        const SolverBlok *last = blok;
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

    cblk_data_handle& get_cblk_handle( const SolverCblk *cblk, int side )
    {
        return get_cblk_child_handle( cblk, side, 0, static_cast<int>( cblk[1].fblokptr - cblk->fblokptr ) );
    }

    cblk_data_handle& get_cblk_child_handle( const SolverCblk *cblk,
                                             int               side,
                                             int               offset,
                                             int               nbblok )
    {
        /* CCCL STF doesn't support dynamic sub-handles, so we register one
         * logical_data per cblk and treat (offset, nbblok) as advisory only.
         * Kernels that need a sub-region recompute the pointer from coefind. */
        (void)offset;
        (void)nbblok;

        const int full_nbblok = static_cast<int>( cblk[1].fblokptr - cblk->fblokptr );
        cblk_data_key key{ cblk, side, 0, full_nbblok };
        auto it = cblk_handles.find( key );
        if ( it != cblk_handles.end() ) {
            return it->second;
        }

        double *base = static_cast<double *>( cblk_getdata( cblk, static_cast<pastix_coefside_t>( side ) ) );
        _CCCL_ASSERT( base != nullptr, "CUDASTF cblk data cannot be null" );

        SolverBlok *fblok = cblk->fblokptr;
        SolverBlok *lblok = cblk[1].fblokptr;
        std::size_t element_count;

        if ( lblok->coefind == 0 ) {
            pastix_int_t nbrow = 0;
            for ( SolverBlok *blok = fblok; blok < lblok; ++blok ) {
                nbrow += blok_rownbr( blok );
            }
            element_count = static_cast<std::size_t>( nbrow ) *
                            static_cast<std::size_t>( cblk_colnbr( cblk ) );
        }
        else {
            element_count = static_cast<std::size_t>( lblok->coefind );
        }

        auto handle = ctx.logical_data( make_slice( base, element_count ) );
        handle.set_symbol( std::string( "cblk_" ) + std::to_string( cblk->gcblknum ) +
                           "_" + ( side == PastixUCoef ? "u" : "l" ) );
        auto inserted = cblk_handles.emplace( key, std::move( handle ) );
        return inserted.first->second;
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

std::size_t cblk_element_count( const SolverCblk *cblk )
{
    const SolverBlok *fblok = cblk->fblokptr;
    const SolverBlok *lblok = cblk[1].fblokptr;

    if ( lblok->coefind == 0 ) {
        pastix_int_t nbrow = 0;
        for ( const SolverBlok *blok = fblok; blok < lblok; ++blok ) {
            nbrow += blok_rownbr( blok );
        }
        return static_cast<std::size_t>( nbrow ) *
               static_cast<std::size_t>( cblk_colnbr( cblk ) );
    }
    return static_cast<std::size_t>( lblok->coefind );
}

void cpu_cblk_dgemmsp( const SolverCblk *cblk,
                       const SolverBlok *blok,
                       SolverCblk       *fcblk,
                       int               sideA,
                       int               sideB,
                       int               trans )
{
    SolverMatrix *solvmtx = current_session->solvmtx;
    double *A = static_cast<double *>( cblk_getdata( cblk, static_cast<pastix_coefside_t>( sideA ) ) );
    double *B = static_cast<double *>( cblk_getdata( cblk, static_cast<pastix_coefside_t>( sideB ) ) );
    double *C = static_cast<double *>( cblk_getdata( fcblk, static_cast<pastix_coefside_t>( sideA ) ) );
    cpucblk_dgemmsp( static_cast<pastix_coefside_t>( sideA ),
                     static_cast<pastix_trans_t>( trans ),
                     cblk,
                     blok,
                     fcblk,
                     A,
                     B,
                     C,
                     nullptr,
                     0,
                     &(solvmtx->lowrank) );
}

void cpu_blok_dgemmsp( SolverCblk       *cblk,
                       SolverCblk       *fcblk,
                       const SolverBlok *blokA,
                       const SolverBlok *blokB,
                       const SolverBlok *blokC,
                       int               trans )
{
    SolverMatrix *solvmtx = current_session->solvmtx;
    double *A = static_cast<double *>( cblk_getdata( cblk, PastixLCoef ) ) + blokA->coefind;
    double *B = static_cast<double *>( cblk_getdata( cblk, PastixLCoef ) ) + blokB->coefind;
    double *C = static_cast<double *>( cblk_getdata( fcblk, PastixLCoef ) ) + blokC->coefind;
    cpublok_dgemmsp( static_cast<pastix_trans_t>( trans ),
                     cblk,
                     fcblk,
                     static_cast<pastix_int_t>( blokA - cblk->fblokptr ),
                     static_cast<pastix_int_t>( blokB - cblk->fblokptr ),
                     static_cast<pastix_int_t>( blokC - fcblk->fblokptr ),
                     A,
                     B,
                     C,
                     &(solvmtx->lowrank) );
}

void cpu_blok_dtrsmsp( const SolverCblk *cblk,
                       const SolverBlok *blok,
                       int               side,
                       int               uplo,
                       int               trans,
                       int               diag )
{
    SolverMatrix *solvmtx = current_session->solvmtx;
    double *L = static_cast<double *>( cblk_getdata( cblk, PastixLCoef ) );
    cpublok_dtrsmsp( static_cast<pastix_side_t>( side ),
                     static_cast<pastix_uplo_t>( uplo ),
                     static_cast<pastix_trans_t>( trans ),
                     static_cast<pastix_diag_t>( diag ),
                     cblk,
                     static_cast<pastix_int_t>( blok - cblk->fblokptr ),
                     L + cblk->fblokptr->coefind,
                     L + blok->coefind,
                     &(solvmtx->lowrank) );
}

void copy_cblk_device_to_host( const SolverCblk *cblk,
                               int               side,
                               const double     *device_base,
                               cudaStream_t      stream )
{
    double *host_base = static_cast<double *>( cblk_getdata( cblk, static_cast<pastix_coefside_t>( side ) ) );
    std::size_t bytes = cblk_element_count( cblk ) * sizeof(double);
    cuda_safe_call( cudaMemcpyAsync( host_base,
                                     device_base,
                                     bytes,
                                     cudaMemcpyDeviceToHost,
                                     stream ) );
    cuda_safe_call( cudaStreamSynchronize( stream ) );
}
} // namespace

extern "C" void
pastix_cudastf_task_skeleton_begin_device( pastix_data_t *pastix_data,
                                           SolverMatrix  *solvmtx,
                                           int            device_id )
{
    (void)pastix_data;
    (void)device_id;

    current_session = std::make_unique<replay_task_session>( solvmtx );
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
    auto t = current_session->ctx.task( exec_place::host(),
                                        L.rw() );
    t.set_symbol( std::string( "panel_cblk_potrf_" ) + std::to_string( cblk->gcblknum ) );
    t->*[solvmtx = current_session->solvmtx, cblk]( cudaStream_t stream, auto L_data ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            void *expected = cblk_getdata( cblk, PastixLCoef );
            fprintf( stderr,
                     "panel cblk=%ld: handle=%p expected=%p match=%d\n",
                     (long)cblk->gcblknum,
                     (void *)L_data.data_handle(),
                     expected,
                     L_data.data_handle() == expected );
        }
        copy_cblk_device_to_host( cblk, PastixLCoef, L_data.data_handle(), stream );
        cpucblk_dpotrfsp1d_panel( solvmtx, cblk, cblk_getdata( cblk, PastixLCoef ) );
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

    auto& L = current_session->get_cblk_handle( cblk, PastixLCoef );
    auto t = current_session->ctx.task( exec_place::host(),
                                        L.rw() );
    t.set_symbol( std::string( "diag_blok_potrf_" ) + std::to_string( cblk->gcblknum ) );
    t->*[solvmtx = current_session->solvmtx, cblk]( cudaStream_t stream, auto L_data ) {
        double *host_L = static_cast<double *>( cblk_getdata( cblk, PastixLCoef ) );
        copy_cblk_device_to_host( cblk, PastixLCoef, L_data.data_handle(), stream );
        cpucblk_dpotrfsp1d_potrf( solvmtx, cblk, host_L + cblk->fblokptr->coefind );
    };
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
        if ( ab_alias ) {
            auto t = current_session->ctx.task( exec_place::host(),
                                                A.read(),
                                                C.rw() );
            t.set_symbol( symbol );
            t->*[cblk, blok, fcblk,
                 sideA = static_cast<pastix_coefside_t>( sideA ),
                 trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto C_data ) {
                copy_cblk_device_to_host( cblk, sideA, A_data.data_handle(), stream );
                copy_cblk_device_to_host( fcblk, sideA, C_data.data_handle(), stream );
                cpu_cblk_dgemmsp( cblk, blok, fcblk, sideA, sideA, trans );
            };
        }
        else {
            auto t = current_session->ctx.task( exec_place::host(),
                                                A.read(),
                                                B.read(),
                                                C.rw() );
            t.set_symbol( symbol );
            t->*[cblk, blok, fcblk,
                 sideA = static_cast<pastix_coefside_t>( sideA ),
                 sideB = static_cast<pastix_coefside_t>( sideB ),
                 trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto B_data, auto C_data ) {
                copy_cblk_device_to_host( cblk, sideA, A_data.data_handle(), stream );
                copy_cblk_device_to_host( cblk, sideB, B_data.data_handle(), stream );
                copy_cblk_device_to_host( fcblk, sideA, C_data.data_handle(), stream );
                cpu_cblk_dgemmsp( cblk, blok, fcblk, sideA, sideB, trans );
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
    auto& A = current_session->get_cblk_handle( cblk, sideA );
    auto& B = current_session->get_cblk_handle( cblk, sideB );
    auto& C = current_session->get_cblk_handle( fcblk, sideA );
    pastix_int_t blok_mk = static_cast<pastix_int_t>( blokA - cblk->fblokptr );
    pastix_int_t blok_nk = static_cast<pastix_int_t>( blokB - cblk->fblokptr );
    pastix_int_t blok_mn = static_cast<pastix_int_t>( blokC - fcblk->fblokptr );
    const bool ab_alias = ( &A == &B );
    const std::string symbol = std::string( "blok_dgemmsp_" ) + std::to_string( cblk->gcblknum ) +
                               "_" + std::to_string( fcblk->gcblknum );
    if ( ab_alias ) {
        auto t = current_session->ctx.task( exec_place::device( device_id ),
                                            A.read(),
                                            C.rw() );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             fcblk,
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
                const double *Aptr = A_data.data_handle() + ( cblk->fblokptr + childA.offset )->coefind;
                const double *Bptr = A_data.data_handle() + ( cblk->fblokptr + childB.offset )->coefind;
                double *Cptr = C_data.data_handle() + ( fcblk->fblokptr + childC.offset )->coefind;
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
                                            A.read(),
                                            B.read(),
                                            C.rw() );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             fcblk,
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
                const double *Aptr = A_data.data_handle() + ( cblk->fblokptr + childA.offset )->coefind;
                const double *Bptr = B_data.data_handle() + ( cblk->fblokptr + childB.offset )->coefind;
                double *Cptr = C_data.data_handle() + ( fcblk->fblokptr + childC.offset )->coefind;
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
        auto& A = current_session->get_cblk_handle( cblk, sideA );
        auto& B = current_session->get_cblk_handle( cblk, sideB );
        auto& C = current_session->get_cblk_handle( fcblk, sideA );
        const bool ab_alias = ( &A == &B );
        const std::string symbol = std::string( "replay_host_blok_dgemmsp_" ) +
                                   std::to_string( cblk->gcblknum ) +
                                   "_" + std::to_string( fcblk->gcblknum );
        if ( ab_alias ) {
            auto t = current_session->ctx.task( exec_place::host(),
                                                A.read(),
                                                C.rw() );
            t.set_symbol( symbol );
            t->*[cblk, fcblk, blokA, blokB, blokC,
                 childA, childB, childC,
                 trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto C_data ) {
                copy_cblk_device_to_host( cblk, PastixLCoef, A_data.data_handle(), stream );
                copy_cblk_device_to_host( fcblk, PastixLCoef, C_data.data_handle(), stream );
                cpu_blok_dgemmsp( cblk, fcblk, cblk->fblokptr + childA.offset, cblk->fblokptr + childB.offset, fcblk->fblokptr + childC.offset, trans );
            };
        }
        else {
            auto t = current_session->ctx.task( exec_place::host(),
                                                A.read(),
                                                B.read(),
                                                C.rw() );
            t.set_symbol( symbol );
            t->*[cblk, fcblk, blokA, blokB, blokC,
                 childA, childB, childC,
                 trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto B_data, auto C_data ) {
                copy_cblk_device_to_host( cblk, PastixLCoef, A_data.data_handle(), stream );
                copy_cblk_device_to_host( cblk, PastixLCoef, B_data.data_handle(), stream );
                copy_cblk_device_to_host( fcblk, PastixLCoef, C_data.data_handle(), stream );
                cpu_blok_dgemmsp( cblk, fcblk, cblk->fblokptr + childA.offset, cblk->fblokptr + childB.offset, fcblk->fblokptr + childC.offset, trans );
            };
        }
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
    auto& L = current_session->get_cblk_handle( cblk, coef );
    pastix_int_t blok_m = static_cast<pastix_int_t>( blok - cblk->fblokptr );
    auto t = current_session->ctx.task( exec_place::device( device_id ),
                                        L.rw() );
    t.set_symbol( std::string( "blok_dtrsmsp_" ) + std::to_string( cblk->gcblknum ) +
                  "_" + std::to_string( blok_m ) );
    t->*[expected_device = device_id,
         cblk,
         lowrank = &current_session->solvmtx->lowrank,
         diag_child,
         group,
         blok_m,
         side = static_cast<pastix_side_t>( side ),
         uplo = static_cast<pastix_uplo_t>( uplo ),
         trans = static_cast<pastix_trans_t>( trans ),
         diag = static_cast<pastix_diag_t>( diag ),
         execute_kernel]( cudaStream_t stream, auto L_data ) {
        int current_device = -1;
        cuda_safe_call( cudaGetDevice( &current_device ) );
        _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

        cublasHandle_t& handle = get_cublas_handle( current_device, stream );
        (void)handle;

        if ( execute_kernel ) {
            const double *Aptr = L_data.data_handle() + ( cblk->fblokptr + diag_child.offset )->coefind;
            double *Cptr = L_data.data_handle() + ( cblk->fblokptr + group.offset )->coefind;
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
        auto& L = current_session->get_cblk_handle( cblk, coef );
        const std::string symbol = std::string( "replay_host_blok_dtrsmsp_" ) +
                                   std::to_string( cblk->gcblknum ) +
                                   "_" + std::to_string( static_cast<pastix_int_t>( blok - cblk->fblokptr ) );
        auto t = current_session->ctx.task( exec_place::host(),
                                            L.rw() );
        t.set_symbol( symbol );
        t->*[cblk, blok,
             side = static_cast<pastix_side_t>( side ),
             uplo = static_cast<pastix_uplo_t>( uplo ),
             trans = static_cast<pastix_trans_t>( trans ),
             diag = static_cast<pastix_diag_t>( diag )]( cudaStream_t stream, auto L_data ) {
            copy_cblk_device_to_host( cblk, PastixLCoef, L_data.data_handle(), stream );
            cpu_blok_dtrsmsp( cblk, blok, side, uplo, trans, diag );
        };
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
    current_session->ctx.finalize();
    current_session.reset();
}

extern "C" void
pastix_cudastf_replay_task_skeleton_end( void )
{
    pastix_cudastf_task_skeleton_end();
}
