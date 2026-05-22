/**
 * @file pastix_cudastf_internal.h
 *
 * @brief C bridge for CUDASTF backend internals.
 */
#ifndef _pastix_cudastf_internal_h_
#define _pastix_cudastf_internal_h_

#include "sopalin/pastix_task_trace_key.h"

struct pastix_data_s;
typedef struct pastix_data_s pastix_data_t;
struct sopalin_data_s;
typedef struct sopalin_data_s sopalin_data_t;
struct solver_cblk_s;
typedef struct solver_cblk_s SolverCblk;
struct solver_blok_s;
typedef struct solver_blok_s SolverBlok;
struct solver_matrix_s;
typedef struct solver_matrix_s SolverMatrix;

#ifdef __cplusplus
extern "C" {
#endif

typedef enum pastix_cudastf_replay_arch_e {
    PastixCudastfReplayArchUnknown = 0,
    PastixCudastfReplayArchCPU     = 1,
    PastixCudastfReplayArchCUDA    = 2
} pastix_cudastf_replay_arch_t;

typedef struct pastix_cudastf_replay_entry_s {
    int                          device_id;
    int                          worker_id;
    pastix_cudastf_replay_arch_t arch;
} pastix_cudastf_replay_entry_t;

int  pastix_cudastf_replay_enabled( void );
int  pastix_cudastf_replay_debug_enabled( void );
int  pastix_cudastf_replay_lookup( pastix_task_key_t key,
                                   pastix_cudastf_replay_entry_t *entry );
void pastix_cudastf_replay_load_from_env( void );
void pastix_cudastf_task_skeleton_begin_device( pastix_data_t *pastix_data,
                                                SolverMatrix  *solvmtx,
                                                int            device_id );
void pastix_cudastf_task_skeleton_end( void );
void pastix_cudastf_replay_task_skeleton_begin( pastix_data_t  *pastix_data,
                                                SolverMatrix   *solvmtx );
void pastix_cudastf_replay_task_skeleton_submit( int        codelet_id,
                                                 long long  k0,
                                                 long long  k1,
                                                 long long  k2 );
void pastix_cudastf_task_cblk_dpotrfsp( SolverCblk *cblk );
void pastix_cudastf_task_blok_dpotrfsp( SolverCblk *cblk );
void pastix_cudastf_task_diag_dpotrfsp( SolverCblk *cblk );
void pastix_cudastf_task_cblk_dgemmsp_device( int              device_id,
                                              const SolverCblk *cblk,
                                              const SolverBlok *blok,
                                              SolverCblk       *fcblk,
                                              int              sideA,
                                              int              sideB,
                                              int              trans,
                                              int              execute_kernel );
void pastix_cudastf_task_blok_dgemmsp_device( int              device_id,
                                              SolverCblk       *cblk,
                                              SolverCblk       *fcblk,
                                              const SolverBlok *blokA,
                                              const SolverBlok *blokB,
                                              const SolverBlok *blokC,
                                              int              sideA,
                                              int              sideB,
                                              int              trans,
                                              int              execute_kernel );
void pastix_cudastf_task_blok_dtrsmsp_device( int              device_id,
                                              const SolverCblk *cblk,
                                              const SolverBlok *blok,
                                              int              coef,
                                              int              side,
                                              int              uplo,
                                              int              trans,
                                              int              diag,
                                              int              execute_kernel );
void pastix_cudastf_replay_task_cblk_dgemmsp( pastix_task_key_t  key,
                                              const SolverCblk *cblk,
                                              const SolverBlok *blok,
                                              SolverCblk       *fcblk,
                                              int              sideA,
                                              int              sideB,
                                              int              trans,
                                              int              execute_kernel );
void pastix_cudastf_replay_task_blok_dgemmsp( pastix_task_key_t key,
                                              SolverCblk       *cblk,
                                              SolverCblk       *fcblk,
                                              const SolverBlok *blokA,
                                              const SolverBlok *blokB,
                                              const SolverBlok *blokC,
                                              int              sideA,
                                              int              sideB,
                                              int              trans,
                                              int              execute_kernel );
void pastix_cudastf_replay_task_blok_dtrsmsp( pastix_task_key_t key,
                                              const SolverCblk *cblk,
                                              const SolverBlok *blok,
                                              int              coef,
                                              int              side,
                                              int              uplo,
                                              int              trans,
                                              int              diag,
                                              int              execute_kernel );
void pastix_cudastf_replay_task_skeleton_end( void );

#ifdef __cplusplus
}
#endif

#endif /* _pastix_cudastf_internal_h_ */
