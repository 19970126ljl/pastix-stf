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

#include "sopalin/pastix_task_trace_key.h"
#include <starpu.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/* Public API.                                                                */
/* ------------------------------------------------------------------------- */

void pastix_starpu_tracing_init( void );
void pastix_starpu_tracing_finalize( void );
void pastix_starpu_trace_pause( void );
void pastix_starpu_trace_resume( void );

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

#ifdef __cplusplus
}
#endif

#endif /* _pastix_starpu_trace_h_ */
