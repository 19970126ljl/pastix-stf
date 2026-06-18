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
                                             cudaStream_t       stream,
                                             cublasHandle_t     handle );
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
                                             cudaStream_t       stream,
                                             cublasHandle_t     handle );
extern "C" pastix_fixdbl_t gpublok_dtrsmsp( pastix_side_t      side,
                                             pastix_uplo_t      uplo,
                                             pastix_trans_t     trans,
                                             pastix_diag_t      diag,
                                             const SolverCblk  *cblk,
                                             pastix_int_t       blok_m,
                                             const void        *A,
                                             void              *C,
                                             const pastix_lr_t *lowrank,
                                             cudaStream_t       stream,
                                             cublasHandle_t     handle );

extern "C" void pastix_cudastf_init_cublaslt( void );  /* P5: defined in gpu_dgemmsp.c */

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

    /*
     * Select the CUDASTF backend at construction. stream_ctx is the default and
     * reproduces the historical behaviour exactly; graph_ctx is opt-in via the
     * PASTIX_CUDASTF_CTX=graph env var (see pastix_cudastf_init). graph_ctx wraps
     * each ctx.task body in CUDA stream capture, so task lambdas must remain
     * capture-safe (no synchronous cudaMalloc inside the body).
     */
    explicit pastix_cudastf_runtime( bool use_graph )
        : ctx( use_graph ? context( graph_ctx{} ) : context() )
    {
    }
};

/*
 * Read the PASTIX_CUDASTF_CTX env var once per runtime bring-up. Default (unset
 * or unrecognized) is stream_ctx and reproduces the historical behaviour; "graph"
 * selects graph_ctx, whose ctx.task bodies run under CUDA stream capture and so
 * must stay capture-safe (no synchronous cudaMalloc inside the body).
 */
static bool pastix_cudastf_use_graph_ctx()
{
    const char *ctx_env = std::getenv( "PASTIX_CUDASTF_CTX" );
    const bool use_graph = ( ctx_env != nullptr ) && ( std::string( ctx_env ) == "graph" );
    if ( ctx_env != nullptr ) {
        fprintf( stderr,
                 "pastix_cudastf: using %s context (PASTIX_CUDASTF_CTX=%s)\n",
                 use_graph ? "graph_ctx" : "stream_ctx",
                 ctx_env );
    }
    return use_graph;
}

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

bool force_gpu_replay_cpu_tasks()
{
    return ( std::getenv( "PASTIX_FORCE_GPU_REPLAY_CPU_TASKS" ) != nullptr );
}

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

/* P5: device-keyed cuBLAS handle (one per device). Pre-warmed in begin_device
 * so cuBLAS's first-use alloc (288 bytes for the gemm heuristic) happens outside
 * stream capture. cublasSetStream is called per-use to bind to the task's stream. */
std::unordered_map<int, cublasHandle_t> cublas_handles;
std::unordered_map<int, void *> cublas_workspaces;
static constexpr size_t cublas_workspace_bytes = 4ull * 1024ull * 1024ull;
std::mutex cublas_handles_mutex;

cublasHandle_t& get_cublas_handle( int device_id, cudaStream_t stream )
{
    std::lock_guard<std::mutex> lock( cublas_handles_mutex );
    cublasHandle_t& handle = cublas_handles[device_id];
    if ( handle == cublasHandle_t() ) {
        cuda_safe_call( cudaSetDevice( device_id ) );
        cuda_safe_call( cublasCreate( &handle ) );
    }
    void *&workspace = cublas_workspaces[device_id];
    if ( workspace == nullptr ) {
        cuda_safe_call( cudaSetDevice( device_id ) );
        cuda_safe_call( cudaMalloc( &workspace, cublas_workspace_bytes ) );
    }
    cuda_safe_call( cublasSetStream( handle, stream ) );
    cuda_safe_call( cublasSetWorkspace( handle, workspace, cublas_workspace_bytes ) );
    return handle;
}

/* P5 PRE-WARM: trigger cuBLAS's first-use internal alloc on the handle, outside
 * stream capture (begin_device runs before any task body is captured). Uses a
 * dummy gemm with a representative shape (K=160, matching pastix's cblk width).
 * The alloc lands on the real stream (ctx.fence()), not in a child graph. */
void prewarm_cublas_handle( context& ctx, int device_id )
{
    cuda_safe_call( cudaSetDevice( device_id ) );
    std::lock_guard<std::mutex> lock( cublas_handles_mutex );
    cublasHandle_t& h = cublas_handles[device_id];
    if ( h == cublasHandle_t() ) {
        cuda_safe_call( cublasCreate( &h ) );
    }
    void *&workspace = cublas_workspaces[device_id];
    if ( workspace == nullptr ) {
        cuda_safe_call( cudaMalloc( &workspace, cublas_workspace_bytes ) );
    }
    cudaStream_t fence = ctx.fence();
    cuda_safe_call( cublasSetStream( h, fence ) );
    cuda_safe_call( cublasSetWorkspace( h, workspace, cublas_workspace_bytes ) );
    const int n = 160;
    double *dA = nullptr, *dB = nullptr, *dC = nullptr;
    cuda_safe_call( cudaMalloc( &dA, n * n * sizeof(double) ) );
    cuda_safe_call( cudaMalloc( &dB, n * n * sizeof(double) ) );
    cuda_safe_call( cudaMalloc( &dC, n * n * sizeof(double) ) );
    cuda_safe_call( cudaMemsetAsync( dA, 0, n * n * sizeof(double), fence ) );
    cuda_safe_call( cudaMemsetAsync( dB, 0, n * n * sizeof(double), fence ) );
    double alpha = 0.0, beta = 0.0;
    cublasDgemm_v2( h, CUBLAS_OP_N, CUBLAS_OP_T, n, n, n, &alpha, dA, n, dB, n, &beta, dC, n );

    /* P5: also warm the TRSM heuristic (cublasDtrsm_v2 on this handle). The TRSM
     * has its own per-shape heuristic separate from GEMM's. Without this warmup,
     * the first captured TRSM on each device allocs → MemAlloc → rejected. */
    double trsm_alpha = 1.0;
    cublasDtrsm_v2( h, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER,
                    CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT,
                    n, n, &trsm_alpha, dA, n, dC, n );

    cuda_safe_call( cudaStreamSynchronize( fence ) );
    cuda_safe_call( cudaFree( dA ) );
    cuda_safe_call( cudaFree( dB ) );
    cuda_safe_call( cudaFree( dC ) );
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
        pastix_data->cudastf = new pastix_cudastf_runtime( pastix_cudastf_use_graph_ctx() );
    }

    auto *rt = static_cast<pastix_cudastf_runtime *>( pastix_data->cudastf );
    current_session = std::make_unique<replay_task_session>( rt->ctx, solvmtx );

    /* P5 PRE-WARM: trigger cuBLAS first-use alloc OUTSIDE capture (before any
     * task body runs). Warm ALL GPUs (not just device_id), because multi-GPU
     * replay places tasks on devices 0..N-1 and each device's cuBLAS handle
     * needs its heuristic framework initialized before capture. */
    {
        int gpu_nbr = pastix_data->iparm[IPARM_GPU_NBR];
        if ( gpu_nbr < 1 ) { gpu_nbr = 1; }
        for ( int d = 0; d < gpu_nbr; d++ ) {
            prewarm_cublas_handle( rt->ctx, d );
        }
    }
    pastix_cudastf_init_cublaslt();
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

    if ( std::getenv( "PASTIX_STRIP_PANEL_HOST_POTRF" ) != nullptr ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            fprintf( stderr,
                     "pastix_cudastf: STRIP panel host potrf cblk=%ld\n",
                     (long)cblk->gcblknum );
        }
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

    if ( std::getenv( "PASTIX_STRIP_DIAG_HOST_POTRF" ) != nullptr ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            fprintf( stderr,
                     "pastix_cudastf: STRIP diag host potrf cblk=%ld\n",
                     (long)cblk->gcblknum );
        }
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
                                         int              trans )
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
             trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );

            gpucblk_dgemmsp( sideA,
                              trans,
                              cblk,
                              blok,
                              fcblk,
                              A_data.data_handle(),
                              A_data.data_handle(),
                              C_data.data_handle(),
                              lowrank,
                              stream,
                              handle );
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
             trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto B_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );

            gpucblk_dgemmsp( sideA,
                              trans,
                              cblk,
                              blok,
                              fcblk,
                              A_data.data_handle(),
                              B_data.data_handle(),
                              C_data.data_handle(),
                              lowrank,
                              stream,
                              handle );
        };
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: cblk_dgemmsp data task cblk=%ld blok=%ld fcblk=%ld on device=%d\n",
                 (long)cblk->gcblknum,
                 (long)( blok - cblk->fblokptr ),
                 (long)fcblk->gcblknum,
                 device_id );
    }
}

extern "C" void
pastix_cudastf_replay_task_cblk_dgemmsp( pastix_task_key_t  key,
                                         const SolverCblk *cblk,
                                         const SolverBlok *blok,
                                         SolverCblk       *fcblk,
                                         int              sideA,
                                         int              sideB,
                                         int              trans )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( key, &entry ) ) {
        return;
    }

    if ( ( entry.device_id == 1 ) && ( std::getenv( "PASTIX_STRIP_CBLK_GEMM_DEVICE1" ) != nullptr ) ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            fprintf( stderr,
                     "pastix_cudastf: STRIP device1 replay cblk_dgemmsp key=(%d,%lld,%lld,%lld) arch=%d\n",
                     key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2, entry.arch );
        }
        return;
    }

    if ( entry.arch == PastixCudastfReplayArchCPU ) {
        if ( force_gpu_replay_cpu_tasks() ) {
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: FORCE GPU replay cblk_dgemmsp key=(%d,%lld,%lld,%lld) cpu->gpu device=%d\n",
                         key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2, entry.device_id );
            }
            pastix_cudastf_task_cblk_dgemmsp_device( entry.device_id,
                                                     cblk,
                                                     blok,
                                                     fcblk,
                                                     sideA,
                                                     sideB,
                                                     trans );
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: replay cblk_dgemmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d\n",
                         key.codelet_id,
                         (long long)key.k0,
                         (long long)key.k1,
                         (long long)key.k2,
                         entry.arch,
                         entry.device_id );
            }
            return;
        }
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
                                                 trans );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: replay cblk_dgemmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d\n",
                 key.codelet_id,
                 (long long)key.k0,
                 (long long)key.k1,
                 (long long)key.k2,
                 entry.arch,
                 entry.device_id );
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
                                         int              trans )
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
    const std::size_t childA_local_offset = replay_task_session::child_local_offset( cblk, childA, blokA );
    const std::size_t childB_local_offset = replay_task_session::child_local_offset( cblk, childB, blokB );
    const std::size_t childC_local_offset = replay_task_session::child_local_offset( fcblk, childC, blokC );
    const bool ab_alias = ( ( childA.offset == childB.offset ) &&
                            ( childA.nbblok == childB.nbblok ) &&
                            ( sideA == sideB ) );
    const std::string symbol = std::string( "blok_dgemmsp_" ) + std::to_string( cblk->gcblknum ) +
                               "_" + std::to_string( fcblk->gcblknum );

     /* P5 per-shape warmup: resolve cuBLASLt heuristic for this EXACT gemm shape
      * OUTSIDE capture (before ctx.task()). The dummy gemm runs on ctx.fence()
      * (a real stream). The task body (same device-keyed handle, same shape)
      * reuses the cached heuristic → no cudaMallocAsync → no MemAlloc node. */
    {
        cuda_safe_call( cudaSetDevice( device_id ) );
        pastix_int_t warmK = cblk_colnbr( cblk );
        pastix_int_t warmM = blok_rownbr( blokA );
        pastix_int_t warmN = blok_rownbr( blokB );
        if ( warmM > 0 && warmN > 0 && warmK > 0 ) {
            static double *sA = nullptr, *sB = nullptr, *sC = nullptr;
            static size_t   sSz = 0;
            size_t needSz = (size_t)warmM * (size_t)warmK;
            if ( needSz > sSz ) {
                if ( sA ) { cudaFree( sA ); cudaFree( sB ); cudaFree( sC ); }
                sSz = needSz * 2;
                cudaMalloc( &sA, sSz * sizeof(double) );
                cudaMalloc( &sB, sSz * sizeof(double) );
                cudaMalloc( &sC, sSz * sizeof(double) );
            }
            cudaStream_t fence = current_session->ctx.fence();
            cublasHandle_t& wh = get_cublas_handle( device_id, fence );
            cublasOperation_t opb = (trans == PastixTrans)    ? CUBLAS_OP_T
                                 : (trans == PastixConjTrans) ? CUBLAS_OP_C
                                                              : CUBLAS_OP_N;
            double alpha = 0.0, beta = 0.0;
            cublasDgemm_v2( wh, CUBLAS_OP_N, opb,
                            (int)warmM, (int)warmN, (int)warmK,
                            &alpha, sA, (int)warmM, sB, (int)warmN,
                            &beta,  sC, (int)warmM );
        }
    }

    if ( ab_alias ) {
        auto t = current_session->ctx.task( exec_place::device( device_id ),
                                            A.read( data_place::device( device_id ) ),
                                            C.rw( data_place::device( device_id ) ) );
        t.set_symbol( symbol );
        t->*[expected_device = device_id,
             cblk,
             fcblk,
             lowrank = &current_session->solvmtx->lowrank,
             childA_local_offset,
             childB_local_offset,
             childC_local_offset,
             blok_mk,
             blok_nk,
             blok_mn,
             trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;

            const double *Aptr = A_data.data_handle() + childA_local_offset;
            const double *Bptr = A_data.data_handle() + childB_local_offset;
            double *Cptr = C_data.data_handle() + childC_local_offset;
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
                             stream,
                             handle );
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
             lowrank = &current_session->solvmtx->lowrank,
             childA_local_offset,
             childB_local_offset,
             childC_local_offset,
             blok_mk,
             blok_nk,
             blok_mn,
             trans = static_cast<pastix_trans_t>( trans )]( cudaStream_t stream, auto A_data, auto B_data, auto C_data ) {
            int current_device = -1;
            cuda_safe_call( cudaGetDevice( &current_device ) );
            _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

            cublasHandle_t& handle = get_cublas_handle( current_device, stream );
            (void)handle;

            const double *Aptr = A_data.data_handle() + childA_local_offset;
            const double *Bptr = B_data.data_handle() + childB_local_offset;
            double *Cptr = C_data.data_handle() + childC_local_offset;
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
                             stream,
                             handle );
        };
    }
    current_session->mark_child_dirty( fcblk, sideA, childC, false );

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: blok_dgemmsp data task cblk=%ld fcblk=%ld blok_mk=%ld blok_nk=%ld blok_mn=%ld on device=%d\n",
                 (long)cblk->gcblknum,
                 (long)fcblk->gcblknum,
                 (long)blok_mk,
                 (long)blok_nk,
                 (long)blok_mn,
                 device_id );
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
                                         int              trans )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( key, &entry ) ) {
        return;
    }

    if ( ( entry.device_id == 1 ) && ( std::getenv( "PASTIX_STRIP_BLOK_GEMM_DEVICE1" ) != nullptr ) ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            fprintf( stderr,
                     "pastix_cudastf: STRIP device1 replay blok_gemmsp key=(%d,%lld,%lld,%lld) arch=%d\n",
                     key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2, entry.arch );
        }
        return;
    }

    if ( entry.arch == PastixCudastfReplayArchCPU ) {
        if ( force_gpu_replay_cpu_tasks() ) {
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: FORCE GPU replay blok_dgemmsp key=(%d,%lld,%lld,%lld) cpu->gpu device=%d\n",
                         key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2, entry.device_id );
            }
            pastix_cudastf_task_blok_dgemmsp_device( entry.device_id,
                                                     cblk,
                                                     fcblk,
                                                     blokA,
                                                     blokB,
                                                     blokC,
                                                     sideA,
                                                     sideB,
                                                     trans );
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: replay blok_dgemmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d\n",
                         key.codelet_id,
                         (long long)key.k0,
                         (long long)key.k1,
                         (long long)key.k2,
                         entry.arch,
                         entry.device_id );
            }
            return;
        }
        auto childA = replay_task_session::grouped_child( cblk, blokA );
        auto childB = replay_task_session::grouped_child( cblk, blokB );
        auto childC = replay_task_session::grouped_child( fcblk, blokC );
        current_session->ensure_child_packed_on_host( cblk, sideA, childA );
        current_session->ensure_child_packed_on_host( cblk, sideB, childB );
        current_session->ensure_child_packed_on_host( fcblk, sideA, childC );
        auto& A = current_session->get_cblk_child_handle( cblk, sideA, childA );
        auto& B = current_session->get_cblk_child_handle( cblk, sideB, childB );
        auto& C = current_session->get_cblk_child_handle( fcblk, sideA, childC );
        const std::size_t childA_local_offset = replay_task_session::child_local_offset( cblk, childA, blokA );
        const std::size_t childB_local_offset = replay_task_session::child_local_offset( cblk, childB, blokB );
        const std::size_t childC_local_offset = replay_task_session::child_local_offset( fcblk, childC, blokC );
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
                 childA_local_offset,
                 childB_local_offset,
                 childC_local_offset,
                 blok_mk = static_cast<pastix_int_t>( blokA - cblk->fblokptr ),
                 blok_nk = static_cast<pastix_int_t>( blokB - cblk->fblokptr ),
                 blok_mn = static_cast<pastix_int_t>( blokC - fcblk->fblokptr ),
                 trans = static_cast<pastix_trans_t>( trans )]( auto A_data, auto C_data ) {
                const double *Aptr = A_data.data_handle() + childA_local_offset;
                const double *Bptr = A_data.data_handle() + childB_local_offset;
                double *Cptr = C_data.data_handle() + childC_local_offset;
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
                 childA_local_offset,
                 childB_local_offset,
                 childC_local_offset,
                 blok_mk = static_cast<pastix_int_t>( blokA - cblk->fblokptr ),
                 blok_nk = static_cast<pastix_int_t>( blokB - cblk->fblokptr ),
                 blok_mn = static_cast<pastix_int_t>( blokC - fcblk->fblokptr ),
                 trans = static_cast<pastix_trans_t>( trans )]( auto A_data, auto B_data, auto C_data ) {
                const double *Aptr = A_data.data_handle() + childA_local_offset;
                const double *Bptr = B_data.data_handle() + childB_local_offset;
                double *Cptr = C_data.data_handle() + childC_local_offset;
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
                                                 trans );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: replay blok_dgemmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d\n",
                 key.codelet_id,
                 (long long)key.k0,
                 (long long)key.k1,
                 (long long)key.k2,
                 entry.arch,
                 entry.device_id );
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
                                         int              diag )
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
    const std::size_t target_local_offset = replay_task_session::child_local_offset( cblk, group, blok );

    /* P5 exact-shape TRSM warmup: the generic 160x160 warmup was insufficient on
     * device 1. Warm the FIRST REAL trsm shape on this device, outside capture,
     * using the SAME handle that the task body will reuse. */
    {
        cuda_safe_call( cudaSetDevice( device_id ) );
        cudaStream_t fence = current_session->ctx.fence();
        cublasHandle_t& wh = get_cublas_handle( device_id, fence );
        int warmN = (int)cblk_colnbr( cblk );
        int warmM = (int)blok_rownbr( blok );
        static double *sA = nullptr, *sC = nullptr;
        static size_t sSz = 0;
        size_t needA = (size_t)warmN * (size_t)warmN;
        size_t needC = (size_t)warmM * (size_t)warmN;
        size_t need  = (needA > needC) ? needA : needC;
        if ( need > sSz ) {
            if ( sA ) { cudaFree( sA ); cudaFree( sC ); }
            sSz = need;
            cudaMalloc( &sA, sSz * sizeof(double) );
            cudaMalloc( &sC, sSz * sizeof(double) );
        }
        double alpha = 1.0;
        cublasDtrsm_v2( wh,
                        (side == PastixLeft) ? CUBLAS_SIDE_LEFT : CUBLAS_SIDE_RIGHT,
                        (uplo == PastixUpper) ? CUBLAS_FILL_MODE_UPPER : CUBLAS_FILL_MODE_LOWER,
                        (trans == PastixTrans) ? CUBLAS_OP_T : ((trans == PastixConjTrans) ? CUBLAS_OP_C : CUBLAS_OP_N),
                        (diag == PastixUnit) ? CUBLAS_DIAG_UNIT : CUBLAS_DIAG_NON_UNIT,
                        warmM, warmN, &alpha, sA, warmN, sC, warmM );
        cudaStreamSynchronize( fence );
    }

    if ( ( device_id == 1 ) && ( std::getenv( "PASTIX_STRIP_BLOK_TRSM_DEVICE1" ) != nullptr ) ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            fprintf( stderr,
                     "pastix_cudastf: STRIP device1 blok_trsmsp cblk=%ld blok_m=%ld\n",
                     (long)cblk->gcblknum, (long)blok_m );
        }
        return;
    }

    auto t = current_session->ctx.task( exec_place::device( device_id ),
                                        diag_handle.read( data_place::device( device_id ) ),
                                        target_handle.rw( data_place::device( device_id ) ) );
    t.set_symbol( std::string( "blok_dtrsmsp_" ) + std::to_string( cblk->gcblknum ) +
                  "_" + std::to_string( blok_m ) );
    t->*[expected_device = device_id,
         cblk,
         lowrank = &current_session->solvmtx->lowrank,
         target_local_offset,
         blok_m,
         side = static_cast<pastix_side_t>( side ),
         uplo = static_cast<pastix_uplo_t>( uplo ),
         trans = static_cast<pastix_trans_t>( trans ),
         diag = static_cast<pastix_diag_t>( diag )]( cudaStream_t stream, auto diag_data, auto target_data ) {
        int current_device = -1;
        cuda_safe_call( cudaGetDevice( &current_device ) );
        _CCCL_ASSERT( current_device == expected_device, "CUDASTF placement selected the wrong CUDA device" );

        cublasHandle_t& handle = get_cublas_handle( current_device, stream );
        (void)handle;

        const double *Aptr = diag_data.data_handle();
        double *Cptr = target_data.data_handle() + target_local_offset;
        gpublok_dtrsmsp( side,
                         uplo,
                         trans,
                         diag,
                         cblk,
                         blok_m,
                         Aptr,
                         Cptr,
                         lowrank,
                         stream,
                         handle );
    };
    current_session->mark_child_dirty( cblk, coef, group, false );

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: blok_dtrsmsp data task cblk=%ld blok_m=%ld on device=%d\n",
                 (long)cblk->gcblknum,
                 (long)blok_m,
                 device_id );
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
                                         int              diag )
{
    pastix_cudastf_replay_entry_t entry;

    if ( current_session == nullptr ) {
        return;
    }
    if ( !pastix_cudastf_replay_lookup( key, &entry ) ) {
        return;
    }

    if ( ( entry.device_id == 1 ) && ( std::getenv( "PASTIX_STRIP_BLOK_TRSM_DEVICE1" ) != nullptr ) ) {
        if ( pastix_cudastf_replay_debug_enabled() ) {
            fprintf( stderr,
                     "pastix_cudastf: STRIP device1 replay blok_trsmsp key=(%d,%lld,%lld,%lld) arch=%d\n",
                     key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2, entry.arch );
        }
        return;
    }

    if ( entry.arch == PastixCudastfReplayArchCPU ) {
        if ( force_gpu_replay_cpu_tasks() ) {
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: FORCE GPU replay blok_dtrsmsp key=(%d,%lld,%lld,%lld) cpu->gpu device=%d\n",
                         key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2, entry.device_id );
            }
            pastix_cudastf_task_blok_dtrsmsp_device( entry.device_id,
                                                     cblk,
                                                     blok,
                                                     coef,
                                                     side,
                                                     uplo,
                                                     trans,
                                                     diag );
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: replay blok_dtrsmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d\n",
                         key.codelet_id,
                         (long long)key.k0,
                         (long long)key.k1,
                         (long long)key.k2,
                         entry.arch,
                         entry.device_id );
            }
            return;
        }
        if ( std::getenv( "PASTIX_STRIP_CPU_BLOK_TRSM" ) != nullptr ) {
            if ( pastix_cudastf_replay_debug_enabled() ) {
                fprintf( stderr,
                         "pastix_cudastf: STRIP CPU replay blok_trsmsp key=(%d,%lld,%lld,%lld)\n",
                         key.codelet_id, (long long)key.k0, (long long)key.k1, (long long)key.k2 );
            }
            return;
        }
        auto diag_child = replay_task_session::diag_child();
        auto group = replay_task_session::grouped_child( cblk, blok );
        current_session->ensure_child_packed_on_host( cblk, coef, diag_child );
        current_session->ensure_child_packed_on_host( cblk, coef, group );
        auto& diag_handle = current_session->get_cblk_child_handle( cblk, coef, diag_child );
        auto& group_handle = current_session->get_cblk_child_handle( cblk, coef, group );
        const std::size_t target_local_offset = replay_task_session::child_local_offset( cblk, group, blok );
        const std::string symbol = std::string( "replay_host_blok_dtrsmsp_" ) +
                                   std::to_string( cblk->gcblknum ) +
                                   "_" + std::to_string( static_cast<pastix_int_t>( blok - cblk->fblokptr ) );
        const pastix_lr_t *lowrank = &current_session->solvmtx->lowrank;
        auto t = current_session->ctx.host_launch( diag_handle.read( data_place::host() ),
                                                   group_handle.rw( data_place::host() ) );
        t.set_symbol( symbol );
        t->*[lowrank,
             cblk,
             target_local_offset,
             blok_m = static_cast<pastix_int_t>( blok - cblk->fblokptr ),
             side = static_cast<pastix_side_t>( side ),
             uplo = static_cast<pastix_uplo_t>( uplo ),
             trans = static_cast<pastix_trans_t>( trans ),
             diag = static_cast<pastix_diag_t>( diag )]( auto diag_data, auto group_data ) {
            const double *Aptr = diag_data.data_handle();
            double *Cptr = group_data.data_handle() + target_local_offset;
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
                                                 diag );
    }

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: replay blok_dtrsmsp data task key=(%d,%lld,%lld,%lld) arch=%d device=%d\n",
                 key.codelet_id,
                 (long long)key.k0,
                 (long long)key.k1,
                 (long long)key.k2,
                 entry.arch,
                 entry.device_id );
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
    pastix->cudastf = new pastix_cudastf_runtime( pastix_cudastf_use_graph_ctx() );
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
        for ( auto &kv : cublas_workspaces ) {
            cuda_safe_call( cudaSetDevice( kv.first ) );
            cuda_safe_call( cudaFree( kv.second ) );
        }
        cublas_handles.clear();
        cublas_workspaces.clear();
    }

    delete rt;
    pastix->cudastf = nullptr;
}
