/**
 * @file cudastf_dpotrf.c
 *
 * PaStiX CUDASTF double-precision POTRF scaffold.
 */
#include "common.h"
#include "blend/solver.h"
#include "sopalin/sopalin_data.h"
#include "pastix_dcores.h"
#include "cudastf/pastix_dcudastf.h"
#include "cudastf/pastix_cudastf_internal.h"

typedef enum cudastf_exec_mode_e {
    CudastfExecDeterministic = 0,
    CudastfExecReplayStrict  = 1
} cudastf_exec_mode_t;

typedef struct cudastf_replay_scan_stats_s {
    int gpu_task_count;
    int replay_hit_count;
    int replay_miss_count;
    int cblk_gemmsp_data_count;
    int blok_gemmsp_data_count;
    int blok_trsmsp_data_count;
    int deterministic_gpu_task_count;
    int hard_error;
} cudastf_replay_scan_stats_t;

static int
cudastf_dpotrf_execute_kernels_enabled( void )
{
    return pastix_env_is_on( "PASTIX_CUDASTF_EXECUTE_KERNELS" );
}

static SolverBlok *
cudastf_dpotrf_find_blok_gemmsp_c( const SolverCblk *cblk,
                                   SolverCblk       *fcblk,
                                   const SolverBlok *blokA )
{
    pastix_int_t frownum;
    pastix_int_t lrownum;
    pastix_int_t blok_mn = 0;
    pastix_int_t j = 0;
    SolverBlok  *blokC = fcblk->fblokptr;

    do {
        frownum = blokC->frownum;
        lrownum = blokC->lrownum;
        blok_mn += j;
        j = 1;

        while ( ( blokC < fcblk[1].fblokptr - 1 ) &&
                ( blokC[0].fcblknm == blokC[1].fcblknm ) &&
                ( blokC[0].lcblknm == blokC[1].lcblknm ) )
        {
            blokC++;
            j++;
            lrownum = blokC->lrownum;
        }
        blokC++;
    }
    while ( !( ( blokA->frownum >= frownum ) &&
               ( blokA->lrownum <= lrownum ) ) );

    (void)cblk;
    return fcblk->fblokptr + blok_mn;
}

static int
cudastf_dpotrf_fail( cudastf_replay_scan_stats_t *stats,
                     pastix_error_t               err,
                     const char                  *message )
{
    stats->hard_error = err;
    pastix_print_error( message );
    return 0;
}

static int
cudastf_dpotrf_resolve_replay_entry( cudastf_exec_mode_t            mode,
                                     const pastix_task_key_t       *key,
                                     cudastf_replay_scan_stats_t   *stats,
                                     pastix_cudastf_replay_entry_t *entry )
{
    if ( mode == CudastfExecDeterministic ) {
        entry->device_id = 0;
        entry->worker_id = -1;
        entry->arch = PastixCudastfReplayArchCUDA;
        stats->deterministic_gpu_task_count++;
        return 1;
    }
    else {
        if ( !pastix_cudastf_replay_lookup( *key, entry ) ) {
            char msg[256];
            snprintf( msg, sizeof(msg),
                      "PaStiX CUDASTF replay miss key=(%d,%lld,%lld,%lld)",
                      key->codelet_id,
                      (long long)key->k0,
                      (long long)key->k1,
                      (long long)key->k2 );
            stats->replay_miss_count++;
            return cudastf_dpotrf_fail( stats, PASTIX_ERR_BADPARAMETER, msg );
        }
        stats->replay_hit_count++;
        return 1;
    }
}

static int
cudastf_dpotrf_submit_blok_gemmsp( cudastf_exec_mode_t          mode,
                                   const pastix_task_key_t     *key,
                                   SolverCblk                 *cblk,
                                   SolverCblk                 *fcblk,
                                   const SolverBlok           *blokA,
                                   const SolverBlok           *blokB,
                                   const SolverBlok           *blokC,
                                   cudastf_replay_scan_stats_t *stats )
{
    pastix_cudastf_replay_entry_t entry;

    stats->gpu_task_count++;
    if ( !cudastf_dpotrf_resolve_replay_entry( mode, key, stats, &entry ) ) {
        return 0;
    }

    pastix_cudastf_replay_task_blok_dgemmsp( *key,
                                             cblk,
                                             fcblk,
                                             blokA,
                                             blokB,
                                             blokC,
                                             PastixLCoef,
                                             PastixLCoef,
                                             PastixTrans,
                                             cudastf_dpotrf_execute_kernels_enabled() );
    stats->blok_gemmsp_data_count++;

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: blok_dgemmsp key=(%d,%lld,%lld,%lld) arch=%d device=%d execute=%d\n",
                 key->codelet_id,
                 (long long)key->k0,
                 (long long)key->k1,
                 (long long)key->k2,
                 entry.arch,
                 entry.device_id,
                 cudastf_dpotrf_execute_kernels_enabled() );
    }
    return 1;
}

static int
cudastf_dpotrf_submit_blok_trsmsp( cudastf_exec_mode_t          mode,
                                   const pastix_task_key_t     *key,
                                   const SolverCblk           *cblk,
                                   const SolverBlok           *blok,
                                   int                         coef,
                                   cudastf_replay_scan_stats_t *stats )
{
    pastix_cudastf_replay_entry_t entry;

    stats->gpu_task_count++;
    if ( !cudastf_dpotrf_resolve_replay_entry( mode, key, stats, &entry ) ) {
        return 0;
    }

    pastix_cudastf_replay_task_blok_dtrsmsp( *key,
                                             cblk,
                                             blok,
                                             coef,
                                             PastixRight,
                                             PastixLower,
                                             PastixTrans,
                                             PastixNonUnit,
                                             cudastf_dpotrf_execute_kernels_enabled() );
    stats->blok_trsmsp_data_count++;

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: blok_dtrsmsp key=(%d,%lld,%lld,%lld) arch=%d device=%d execute=%d\n",
                 key->codelet_id,
                 (long long)key->k0,
                 (long long)key->k1,
                 (long long)key->k2,
                 entry.arch,
                 entry.device_id,
                 cudastf_dpotrf_execute_kernels_enabled() );
    }
    return 1;
}

static int
cudastf_dpotrf_submit_cblk_gemmsp( cudastf_exec_mode_t          mode,
                                   const pastix_task_key_t     *key,
                                   const SolverCblk           *cblk,
                                   const SolverBlok           *blok,
                                   SolverCblk                 *fcblk,
                                   cudastf_replay_scan_stats_t *stats )
{
    pastix_cudastf_replay_entry_t entry;

    stats->gpu_task_count++;
    if ( !cudastf_dpotrf_resolve_replay_entry( mode, key, stats, &entry ) ) {
        return 0;
    }

    pastix_cudastf_replay_task_cblk_dgemmsp( *key,
                                             cblk,
                                             blok,
                                             fcblk,
                                             PastixLCoef,
                                             PastixLCoef,
                                             PastixTrans,
                                             cudastf_dpotrf_execute_kernels_enabled() );
    stats->cblk_gemmsp_data_count++;

    if ( pastix_cudastf_replay_debug_enabled() ) {
        fprintf( stderr,
                 "pastix_cudastf: cblk_dgemmsp key=(%d,%lld,%lld,%lld) arch=%d device=%d execute=%d\n",
                 key->codelet_id,
                 (long long)key->k0,
                 (long long)key->k1,
                 (long long)key->k2,
                 entry.arch,
                 entry.device_id,
                 cudastf_dpotrf_execute_kernels_enabled() );
    }
    return 1;
}

static int
cudastf_dpotrf_run_sp2d_rl( pastix_data_t               *pastix_data,
                            sopalin_data_t              *sopalin_data,
                            cudastf_exec_mode_t          mode,
                            cudastf_replay_scan_stats_t *stats )
{
    SolverMatrix *solvmtx = sopalin_data->solvmtx;
    SolverCblk   *cblk, *fcblk;
    SolverBlok   *blok, *lblk;
    pastix_int_t  k, m;

    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );

    cblk = solvmtx->cblktab;
    for ( k = 0; k <= solvmtx->cblkmax1d; k++, cblk++ ) {
        if ( cblk->cblktype & CBLK_IN_SCHUR ) {
            break;
        }
        if ( cblk->cblktype & CBLK_TASKS_2D ) {
            continue;
        }
        if ( cblk->cblktype & ( CBLK_FANIN | CBLK_RECV ) ) {
            continue;
        }

        pastix_cudastf_task_cblk_dpotrfsp( cblk );

        blok = cblk->fblokptr + 1;
        lblk = cblk[1].fblokptr;
        for ( m = 0; blok < lblk; blok++, m++ ) {
            fcblk = solvmtx->cblktab + blok->fcblknm;
            {
                pastix_task_key_t key = PASTIX_KEY_CBLK_GEMMSP( cblk, blok, fcblk, solvmtx );
                if ( !cudastf_dpotrf_submit_cblk_gemmsp( mode, &key, cblk, blok, fcblk, stats ) ) {
                    pastix_cudastf_task_skeleton_end();
                    return stats->hard_error;
                }
            }
        }
    }

    cblk = solvmtx->cblktab + solvmtx->cblkmin2d;
    for ( k = solvmtx->cblkmin2d; k < solvmtx->cblknbr; k++, cblk++ ) {
        if ( cblk->cblktype & CBLK_IN_SCHUR ) {
            continue;
        }
        if ( !( cblk->cblktype & CBLK_TASKS_2D ) ) {
            continue;
        }
        if ( cblk->cblktype & ( CBLK_FANIN | CBLK_RECV ) ) {
            continue;
        }

        pastix_cudastf_task_diag_dpotrfsp( cblk );

        blok = cblk->fblokptr + 1;
        lblk = cblk[1].fblokptr;
        for ( m = 0; blok < lblk; blok++, m++ ) {
            fcblk = solvmtx->cblktab + blok->fcblknm;
            {
                pastix_task_key_t trsm_key = PASTIX_KEY_BLOK_TRSMSP( cblk, blok, PastixLCoef, solvmtx );
                if ( !cudastf_dpotrf_submit_blok_trsmsp( mode, &trsm_key, cblk, blok, PastixLCoef, stats ) ) {
                    pastix_cudastf_task_skeleton_end();
                    return stats->hard_error;
                }
            }
            {
                const SolverBlok *blokA;
                for ( blokA = blok; blokA < lblk; blokA++ ) {
                    SolverBlok *blokC = cudastf_dpotrf_find_blok_gemmsp_c( cblk, fcblk, blokA );
                    pastix_task_key_t key = PASTIX_KEY_BLOK_GEMMSP( blokA, blok, blokC, solvmtx );
                    if ( !cudastf_dpotrf_submit_blok_gemmsp( mode, &key, cblk, fcblk, blokA, blok, blokC, stats ) ) {
                        pastix_cudastf_task_skeleton_end();
                        return stats->hard_error;
                    }
                    while ( ( blokA < lblk ) &&
                            ( blokA[0].fcblknm == blokA[1].fcblknm ) &&
                            ( blokA[0].lcblknm == blokA[1].lcblknm ) )
                    {
                        blokA++;
                    }
                }
            }
            while ( ( blok < lblk ) &&
                    ( blok[0].fcblknm == blok[1].fcblknm ) &&
                    ( blok[0].lcblknm == blok[1].lcblknm ) )
            {
                blok++;
            }
        }
    }

    pastix_cudastf_task_skeleton_end();
    return PASTIX_SUCCESS;
}

void
cudastf_dpotrf( pastix_data_t  *pastix_data,
                sopalin_data_t *sopalin_data )
{
    cudastf_replay_scan_stats_t stats = { 0, 0, 0, 0, 0, 0, 0, 0 };
    cudastf_exec_mode_t mode;
    int rc;

    pastix_cudastf_replay_load_from_env();
    mode = pastix_cudastf_replay_enabled() ? CudastfExecReplayStrict
                                           : CudastfExecDeterministic;

    if ( pastix_data->iparm[IPARM_TASKS2D_LEVEL] == 0 ) {
        fprintf( stderr, "PaStiX CUDASTF execute path currently requires 2D tasks\n" );
        return;
    }
    if ( pastix_data->iparm[IPARM_FACTO_LOOK_SIDE] == PastixFactLeftLooking ) {
        fprintf( stderr, "PaStiX CUDASTF execute path currently supports only right-looking POTRF\n" );
        return;
    }
    if ( ( mode == CudastfExecDeterministic ) &&
         ( pastix_data->iparm[IPARM_GPU_NBR] != 1 ) )
    {
        pastix_print_error( "PaStiX CUDASTF deterministic execute path currently supports only IPARM_GPU_NBR == 1" );
        return;
    }

    rc = cudastf_dpotrf_run_sp2d_rl( pastix_data, sopalin_data, mode, &stats );
    if ( rc != PASTIX_SUCCESS ) {
        fprintf( stderr,
                 "pastix_cudastf: execute failed rc=%d gpu_tasks=%d hits=%d misses=%d deterministic=%d\n",
                 rc,
                 stats.gpu_task_count,
                 stats.replay_hit_count,
                 stats.replay_miss_count,
                 stats.deterministic_gpu_task_count );
        return;
    }

    fprintf( stderr,
             "pastix_cudastf: execute mode=%s gpu_tasks=%d hits=%d misses=%d deterministic=%d cblk_dgemmsp_data=%d blok_dgemmsp_data=%d blok_trsmsp_data=%d\n",
             ( mode == CudastfExecReplayStrict ) ? "replay" : "deterministic",
             stats.gpu_task_count,
             stats.replay_hit_count,
             stats.replay_miss_count,
             stats.deterministic_gpu_task_count,
             stats.cblk_gemmsp_data_count,
             stats.blok_gemmsp_data_count,
             stats.blok_trsmsp_data_count );
}
