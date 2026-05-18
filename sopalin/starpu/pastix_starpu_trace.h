/**
 * @file pastix_starpu_trace.h
 *
 * @brief Record/replay layer for pastix-StarPU task→worker mapping.
 *
 * Records (codelet, k0, k1, k2) → worker_id per task to a TSV file for
 * downstream cross-runtime replay (StarPU baseline, CUDASTF baseline, ...).
 *
 * Activation:
 *   - PASTIX_TRACE_FILE=<path>   enables recording.
 *   - PASTIX_REPLAY_FILE=<path>  enables worker pinning from a previous trace.
 *   - The two are independent (record-only, replay-only, or both).
 *
 * Initialization order (driven from pastix_starpu_init / _finalize in starpu.c):
 *   starpu_init -> pastix_starpu_tracing_init -> ... -> pastix_starpu_tracing_finalize -> starpu_shutdown
 *
 * Precision: identifiers in this header intentionally avoid the precision
 * letter (s/d/c/z) so they are NOT touched by pastix's precisions_rules_py
 * generator when the codelet_*.c files are duplicated per precision. At
 * record time, runtime codelet names (e.g. "cblk_dgemmsp") get the
 * precision letter stripped before lookup.
 *
 * v1 scope: single-process / non-MPI. bloknum is the local index
 * (blok - solvmtx->bloktab). SolverBlok::gbloknm exists in the struct but
 * is unpopulated in this pastix release. For MPI builds the keyed wrapper
 * is a no-op fallback (see pastix_starpu_trace.c).
 *
 * v1 scope: factotype-agnostic keys but LU's L/U pass distinction is NOT
 * encoded. Cholesky (-f 0) is the validated target. Add a side field to
 * pastix_task_key_t if extending to LU.
 */
#ifndef _pastix_starpu_trace_h_
#define _pastix_starpu_trace_h_

#include <stdint.h>
#include <starpu.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Identifier for each pastix sopalin codelet (precision-agnostic).
 * Order must match pastix_starpu_codelet_names[] in pastix_starpu_trace.c.
 */
typedef enum {
    PASTIX_CL_CBLK_GEMMSP = 0,
    PASTIX_CL_BLOK_GEMMSP,
    PASTIX_CL_BLOK_TRSMSP,
    PASTIX_CL_CBLK_POTRFSP,
    PASTIX_CL_BLOK_POTRFSP,
    PASTIX_CL_CBLK_GETRFSP,
    PASTIX_CL_BLOK_GETRFSP,
    PASTIX_CL_CBLK_SYTRFSP,
    PASTIX_CL_BLOK_SYTRFSP,
    PASTIX_CL_CBLK_HETRFSP,
    PASTIX_CL_BLOK_HETRFSP,
    PASTIX_CL_CBLK_PXTRFSP,
    PASTIX_CL_BLOK_PXTRFSP,
    PASTIX_CL_CBLK_ADD,
    PASTIX_CL_BLOK_ADD,
    PASTIX_CL_BLOK_SCALO,
    PASTIX_CL_COUNT
} pastix_codelet_id_t;

/**
 * @brief Stable identifier for a submitted task.
 *
 * (codelet_id, k0, k1, k2) must be unique across the full factorization.
 * -1 in any k slot marks "not applicable" for that codelet.
 *
 * Per-codelet layout (used by PASTIX_KEY_* constructors):
 *
 *   cblk_gemmsp:    k0 = cblk.gcblknum,  k1 = blok-idx,        k2 = fcblk.gcblknum
 *   blok_gemmsp:    k0 = blokA-idx,      k1 = blokB-idx,       k2 = blokC-idx
 *   blok_trsmsp:    k0 = cblk.gcblknum,  k1 = blok-idx,        k2 = coef (0/1)
 *   cblk_*trfsp:    k0 = cblk.gcblknum,  k1 = -1,              k2 = -1
 *   blok_*trfsp:    k0 = cblk.gcblknum,  k1 = -1,              k2 = -1
 *                   (panel-diagonal block, unique by cblk alone)
 *   cblk_add:       k0 = cblk.gcblknum,  k1 = fcblk.gcblknum,  k2 = side
 *   blok_add:       k0 = blok-idx,       k1 = fblok-idx,       k2 = side
 *   blok_scalo:     k0 = cblk.gcblknum,  k1 = blok-idx,        k2 = -1
 */
typedef struct {
    int     codelet_id;
    int64_t k0;
    int64_t k1;
    int64_t k2;
} pastix_task_key_t;

/* ------------------------------------------------------------------------- */
/* Public API.                                                                */
/* ------------------------------------------------------------------------- */

void pastix_starpu_tracing_init( void );
void pastix_starpu_tracing_finalize( void );

/**
 * @brief Allocates a per-task record argument when tracing is active,
 *        returns NULL otherwise. Caller passes the returned pointer to
 *        STARPU_CALLBACK_WITH_ARG_NFREE so record_pop_cb runs (which
 *        consumes and frees the record).
 */
void *pastix_trace_alloc_record( pastix_task_key_t key );

/**
 * @brief Callback registered via STARPU_CALLBACK_WITH_ARG_NFREE for every
 *        traced task. Writes one TSV line and frees the record argument.
 */
void pastix_trace_record_callback( void *arg );

/**
 * @brief Look up the recorded worker_id for a key, or return -1 if no
 *        replay file is loaded / no matching entry exists. The macro
 *        injects STARPU_EXECUTE_ON_WORKER only when this returns >= 0.
 */
int pastix_replay_lookup_worker( pastix_task_key_t key );

/**
 * @brief Take a task produced by starpu_task_build(), apply replay
 *        worker-pinning if configured, then submit. Returns whatever
 *        starpu_task_submit returns (or -1 if @p task is NULL).
 */
int pastix_starpu_submit_built_task( struct starpu_task *task,
                                     pastix_task_key_t   key );

/**
 * @brief Submit-site macro replacing pastix_starpu_insert_task.
 *
 * Expands to starpu_task_build + post-hoc replay pinning + submit. The
 * trace callback is wired via STARPU_CALLBACK_WITH_ARG_NFREE inside the
 * starpu_task_build variadic list — that's the same mechanism
 * PASTIX_STARPU_PROFILING uses, so it stays compatible with the existing
 * profiling hooks (one is a build-time choice).
 *
 * Known limitation in v1: in StarPU 1.4 + pastix's "dmdas" scheduler,
 * callback_func is not invoked for CPU-only codelets (`where=STARPU_CPU`).
 * Empirically only the 3 GPU-eligible codelets fire the callback. For
 * cross-runtime overhead comparison this is sufficient because the
 * CPU-only codelets (panel POTRF/GETRF/SYTRF/HETRF/PXTRF, SCALO, ADD)
 * have a single possible worker class — no mapping ambiguity to record.
 * The recorded GPU codelets (GEMM panel, GEMM block, TRSM block) cover
 * all device-placement decisions that vary across runtimes.
 *
 * starpu_task_build requires a zero-terminated argument list (same
 * convention as pastix_starpu_insert_task it replaces). MPI builds and
 * PASTIX_STARPU_PROFILING builds are NOT supported in v1: both would
 * inject a competing STARPU_CALLBACK arg.
 */
#define pastix_starpu_insert_task_keyed( _codelet_, _key_, ... )            \
    pastix_starpu_submit_built_task(                                        \
        starpu_task_build( (_codelet_),                                     \
            STARPU_CALLBACK_WITH_ARG_NFREE,                                 \
            pastix_trace_record_callback,                                   \
            pastix_trace_alloc_record(_key_),                               \
            ##__VA_ARGS__),                                                 \
        (_key_) )

/* ------------------------------------------------------------------------- */
/* Per-codelet key constructors.                                              */
/* Macro names intentionally omit the precision letter so they survive       */
/* pastix's precision generator unchanged.                                   */
/* ------------------------------------------------------------------------- */

#define PASTIX_KEY_CBLK_GEMMSP( _cblk_, _blok_, _fcblk_, _solvmtx_ )        \
    ((pastix_task_key_t){                                                   \
        .codelet_id = PASTIX_CL_CBLK_GEMMSP,                                \
        .k0 = (int64_t)(_cblk_)->gcblknum,                                  \
        .k1 = (int64_t)((_blok_) - (_solvmtx_)->bloktab),                   \
        .k2 = (int64_t)(_fcblk_)->gcblknum,                                 \
    })

#define PASTIX_KEY_BLOK_GEMMSP( _blokA_, _blokB_, _blokC_, _solvmtx_ )      \
    ((pastix_task_key_t){                                                   \
        .codelet_id = PASTIX_CL_BLOK_GEMMSP,                                \
        .k0 = (int64_t)((_blokA_) - (_solvmtx_)->bloktab),                  \
        .k1 = (int64_t)((_blokB_) - (_solvmtx_)->bloktab),                  \
        .k2 = (int64_t)((_blokC_) - (_solvmtx_)->bloktab),                  \
    })

#define PASTIX_KEY_BLOK_TRSMSP( _cblk_, _blok_, _coef_, _solvmtx_ )         \
    ((pastix_task_key_t){                                                   \
        .codelet_id = PASTIX_CL_BLOK_TRSMSP,                                \
        .k0 = (int64_t)(_cblk_)->gcblknum,                                  \
        .k1 = (int64_t)((_blok_) - (_solvmtx_)->bloktab),                   \
        .k2 = (int64_t)(_coef_),                                            \
    })

#define PASTIX_KEY_PANEL( _id_, _cblk_ )                                    \
    ((pastix_task_key_t){                                                   \
        .codelet_id = (_id_),                                               \
        .k0 = (int64_t)(_cblk_)->gcblknum,                                  \
        .k1 = -1,                                                           \
        .k2 = -1,                                                           \
    })

#define PASTIX_KEY_CBLK_POTRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_CBLK_POTRFSP, (_cblk_) )
#define PASTIX_KEY_BLOK_POTRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_BLOK_POTRFSP, (_cblk_) )
#define PASTIX_KEY_CBLK_GETRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_CBLK_GETRFSP, (_cblk_) )
#define PASTIX_KEY_BLOK_GETRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_BLOK_GETRFSP, (_cblk_) )
#define PASTIX_KEY_CBLK_SYTRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_CBLK_SYTRFSP, (_cblk_) )
#define PASTIX_KEY_BLOK_SYTRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_BLOK_SYTRFSP, (_cblk_) )
#define PASTIX_KEY_CBLK_HETRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_CBLK_HETRFSP, (_cblk_) )
#define PASTIX_KEY_BLOK_HETRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_BLOK_HETRFSP, (_cblk_) )
#define PASTIX_KEY_CBLK_PXTRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_CBLK_PXTRFSP, (_cblk_) )
#define PASTIX_KEY_BLOK_PXTRFSP( _cblk_ ) PASTIX_KEY_PANEL( PASTIX_CL_BLOK_PXTRFSP, (_cblk_) )

#define PASTIX_KEY_CBLK_ADD( _cblk_, _fcblk_, _side_ )                      \
    ((pastix_task_key_t){                                                   \
        .codelet_id = PASTIX_CL_CBLK_ADD,                                   \
        .k0 = (int64_t)(_cblk_)->gcblknum,                                  \
        .k1 = (int64_t)(_fcblk_)->gcblknum,                                 \
        .k2 = (int64_t)(_side_),                                            \
    })

#define PASTIX_KEY_BLOK_ADD( _blok_, _fblok_, _side_, _solvmtx_ )           \
    ((pastix_task_key_t){                                                   \
        .codelet_id = PASTIX_CL_BLOK_ADD,                                   \
        .k0 = (int64_t)((_blok_)  - (_solvmtx_)->bloktab),                  \
        .k1 = (int64_t)((_fblok_) - (_solvmtx_)->bloktab),                  \
        .k2 = (int64_t)(_side_),                                            \
    })

#define PASTIX_KEY_BLOK_SCALO( _cblk_, _blok_, _solvmtx_ )                  \
    ((pastix_task_key_t){                                                   \
        .codelet_id = PASTIX_CL_BLOK_SCALO,                                 \
        .k0 = (int64_t)(_cblk_)->gcblknum,                                  \
        .k1 = (int64_t)((_blok_) - (_solvmtx_)->bloktab),                   \
        .k2 = -1,                                                           \
    })

#ifdef __cplusplus
}
#endif

#endif /* _pastix_starpu_trace_h_ */
