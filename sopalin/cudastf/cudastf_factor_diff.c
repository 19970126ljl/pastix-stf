#include "common.h"
#include "blend/solver.h"
#include "lapacke.h"
#include "sopalin/coeftab_d.h"
#include "pastix_dcores.h"
#include "cudastf/pastix_dcudastf.h"

#include <spm.h>

#include <stdlib.h>

#if defined(PASTIX_WITH_STARPU)
typedef void *starpu_data_handle_t;
typedef struct starpu_cblk_s {
    pastix_int_t          handlenbr;
    starpu_data_handle_t *handletab;
} starpu_cblk_t;
typedef struct starpu_sparse_matrix_desc_s {
    int64_t          mpitag;
    int              typesze;
    pastix_mtxtype_t mtxtype;
    SolverMatrix    *solvmtx;
    starpu_cblk_t   *cblktab_handle;
    void           **gpu_blocktab;
} starpu_sparse_matrix_desc_t;
typedef struct pastix_starpu_interface_s {
    int               id;
    pastix_coeftype_t flttype;
    int               offset;
    int               nbblok;
    size_t            allocsize;
    const SolverCblk *cblk;
    void             *dataptr;
} pastix_starpu_interface_t;
extern void  starpu_task_wait_for_all( void );
extern void *starpu_data_get_interface_on_node( starpu_data_handle_t handle, unsigned node );
extern void  starpu_sparse_matrix_destroy( starpu_sparse_matrix_desc_t *spmtx );
extern void  starpu_sparse_matrix_getoncpu( starpu_sparse_matrix_desc_t *spmtx );
extern void  starpu_resume( void );
extern void  starpu_pause( void );
#ifndef STARPU_MAIN_RAM
#define STARPU_MAIN_RAM 0
#endif
#endif

#include <string.h>

typedef struct solver_cblk_snapshot_s {
    pastix_int_t gcblknum;
    pastix_int_t fcolnum;
    pastix_int_t lcolnum;
    pastix_int_t stride;
    size_t       offset;
} solver_cblk_snapshot_t;

typedef struct solver_snapshot_s {
    pastix_int_t            cblknbr;
    pastix_int_t            bloknbr;
    pastix_int_t            cblkmin2d;
    pastix_int_t            cblkmax1d;
    pastix_int_t            brownum;
    size_t                  value_count;
    solver_cblk_snapshot_t *cblks;
    double                 *lvalues;
} solver_snapshot_t;

static void
solver_snapshot_exit( solver_snapshot_t *snapshot )
{
    if ( snapshot == NULL ) {
        return;
    }
    free( snapshot->cblks );
    free( snapshot->lvalues );
    memset( snapshot, 0, sizeof( *snapshot ) );
}

static const double *
solver_snapshot_source( const SolverMatrix *solv,
                        const SolverCblk   *cblk )
{
#if defined(PASTIX_WITH_STARPU)
    if ( ( solv != NULL ) &&
         ( solv->starpu_desc != NULL ) &&
         ( cblk->ownerid == solv->clustnum ) &&
         !( cblk->cblktype & ( CBLK_TASKS_2D | CBLK_FANIN | CBLK_RECV ) ) &&
         ( cblk->handler[0] != NULL ) )
    {
        pastix_starpu_interface_t *interf;

        interf = (pastix_starpu_interface_t *)starpu_data_get_interface_on_node( cblk->handler[0],
                                                                                  STARPU_MAIN_RAM );
        if ( ( interf != NULL ) && ( interf->dataptr != NULL ) ) {
            return (const double *)interf->dataptr;
        }
    }
#endif

    return (const double *)cblk->lcoeftab;
}

static int
solver_snapshot_from_solver( const SolverMatrix *solv,
                             solver_snapshot_t  *snapshot )
{
    pastix_int_t cblknum;
    size_t       offset = 0;

    memset( snapshot, 0, sizeof( *snapshot ) );
    snapshot->cblknbr   = solv->cblknbr;
    snapshot->bloknbr   = solv->bloknbr;
    snapshot->cblkmin2d = solv->cblkmin2d;
    snapshot->cblkmax1d = solv->cblkmax1d;
    snapshot->brownum   = solv->brownbr;

    snapshot->cblks = calloc( (size_t)solv->cblknbr, sizeof( solver_cblk_snapshot_t ) );
    if ( snapshot->cblks == NULL ) {
        return PASTIX_ERR_INTERNAL;
    }

    for ( cblknum = 0; cblknum < solv->cblknbr; ++cblknum ) {
        const SolverCblk *cblk = solv->cblktab + cblknum;
        solver_cblk_snapshot_t *entry = snapshot->cblks + cblknum;
        size_t values = (size_t)cblk->stride * (size_t)cblk_colnbr( cblk );

        if ( cblk_getdata( cblk, PastixLCoef ) == NULL ) {
            solver_snapshot_exit( snapshot );
            return PASTIX_ERR_INTERNAL;
        }

        entry->gcblknum = cblk->gcblknum;
        entry->fcolnum  = cblk->fcolnum;
        entry->lcolnum  = cblk->lcolnum;
        entry->stride   = cblk->stride;
        entry->offset   = offset;
        offset         += values;
    }

    snapshot->value_count = offset;
    snapshot->lvalues = malloc( offset * sizeof( double ) );
    if ( snapshot->lvalues == NULL ) {
        solver_snapshot_exit( snapshot );
        return PASTIX_ERR_INTERNAL;
    }

    for ( cblknum = 0; cblknum < solv->cblknbr; ++cblknum ) {
        const SolverCblk *cblk = solv->cblktab + cblknum;
        const solver_cblk_snapshot_t *entry = snapshot->cblks + cblknum;
        size_t values = (size_t)cblk->stride * (size_t)cblk_colnbr( cblk );
        const double *source = solver_snapshot_source( solv, cblk );

        if ( source == NULL ) {
            solver_snapshot_exit( snapshot );
            return PASTIX_ERR_INTERNAL;
        }

        memcpy( snapshot->lvalues + entry->offset,
                source,
                values * sizeof( double ) );

    }

    return PASTIX_SUCCESS;
}

static int
solver_snapshot_save( const char             *path,
                      const solver_snapshot_t *snapshot )
{
    FILE *stream = fopen( path, "wb" );

    if ( stream == NULL ) {
        return PASTIX_ERR_IO;
    }

    if ( ( fwrite( &snapshot->cblknbr, sizeof( snapshot->cblknbr ), 1, stream ) != 1 ) ||
         ( fwrite( &snapshot->bloknbr, sizeof( snapshot->bloknbr ), 1, stream ) != 1 ) ||
         ( fwrite( &snapshot->cblkmin2d, sizeof( snapshot->cblkmin2d ), 1, stream ) != 1 ) ||
         ( fwrite( &snapshot->cblkmax1d, sizeof( snapshot->cblkmax1d ), 1, stream ) != 1 ) ||
         ( fwrite( &snapshot->brownum, sizeof( snapshot->brownum ), 1, stream ) != 1 ) ||
         ( fwrite( &snapshot->value_count, sizeof( snapshot->value_count ), 1, stream ) != 1 ) ||
         ( fwrite( snapshot->cblks,
                   sizeof( solver_cblk_snapshot_t ),
                   (size_t)snapshot->cblknbr,
                   stream ) != (size_t)snapshot->cblknbr ) ||
         ( fwrite( snapshot->lvalues,
                   sizeof( double ),
                   snapshot->value_count,
                   stream ) != snapshot->value_count ) )
    {
        fclose( stream );
        return PASTIX_ERR_IO;
    }

    fclose( stream );
    return PASTIX_SUCCESS;
}

static int
solver_snapshot_load( const char        *path,
                      solver_snapshot_t *snapshot )
{
    FILE *stream = fopen( path, "rb" );

    if ( stream == NULL ) {
        return PASTIX_ERR_IO;
    }

    memset( snapshot, 0, sizeof( *snapshot ) );
    if ( ( fread( &snapshot->cblknbr, sizeof( snapshot->cblknbr ), 1, stream ) != 1 ) ||
         ( fread( &snapshot->bloknbr, sizeof( snapshot->bloknbr ), 1, stream ) != 1 ) ||
         ( fread( &snapshot->cblkmin2d, sizeof( snapshot->cblkmin2d ), 1, stream ) != 1 ) ||
         ( fread( &snapshot->cblkmax1d, sizeof( snapshot->cblkmax1d ), 1, stream ) != 1 ) ||
         ( fread( &snapshot->brownum, sizeof( snapshot->brownum ), 1, stream ) != 1 ) ||
         ( fread( &snapshot->value_count, sizeof( snapshot->value_count ), 1, stream ) != 1 ) )
    {
        fclose( stream );
        return PASTIX_ERR_IO;
    }

    snapshot->cblks = calloc( (size_t)snapshot->cblknbr, sizeof( solver_cblk_snapshot_t ) );
    snapshot->lvalues = malloc( snapshot->value_count * sizeof( double ) );
    if ( ( snapshot->cblks == NULL ) || ( snapshot->lvalues == NULL ) ) {
        fclose( stream );
        solver_snapshot_exit( snapshot );
        return PASTIX_ERR_INTERNAL;
    }

    if ( ( fread( snapshot->cblks,
                  sizeof( solver_cblk_snapshot_t ),
                  (size_t)snapshot->cblknbr,
                  stream ) != (size_t)snapshot->cblknbr ) ||
         ( fread( snapshot->lvalues,
                  sizeof( double ),
                  snapshot->value_count,
                  stream ) != snapshot->value_count ) )
    {
        fclose( stream );
        solver_snapshot_exit( snapshot );
        return PASTIX_ERR_IO;
    }

    fclose( stream );
    return PASTIX_SUCCESS;
}

static int
solver_snapshot_diff( const solver_snapshot_t *snapshotA,
                      const solver_snapshot_t *snapshotB,
                      pastix_int_t            *diff_out )
{
    pastix_int_t cblknum;
    pastix_int_t diff = 0;
    pastix_int_t zero_cblk_count = 0;
    pastix_int_t diff_2d_count = 0;
    pastix_int_t first_diff_cblk = -1;
    double       first_diff_res  = 0.;
    double      *work = NULL;
    size_t       work_count = 0;
    double       eps = LAPACKE_dlamch_work( 'e' );
    double       top_res[3] = { 0., 0., 0. };
    pastix_int_t top_cblk[3] = { -1, -1, -1 };

    if ( snapshotA->cblknbr != snapshotB->cblknbr ) {
        fprintf( stderr,
                 "factor_diff structure mismatch: cblknbr %ld vs %ld\n",
                 (long)snapshotA->cblknbr,
                 (long)snapshotB->cblknbr );
        diff++;
    }
    if ( snapshotA->bloknbr != snapshotB->bloknbr ) {
        fprintf( stderr,
                 "factor_diff structure mismatch: bloknbr %ld vs %ld\n",
                 (long)snapshotA->bloknbr,
                 (long)snapshotB->bloknbr );
        diff++;
    }
    if ( snapshotA->cblkmin2d != snapshotB->cblkmin2d ) {
        fprintf( stderr,
                 "factor_diff structure mismatch: cblkmin2d %ld vs %ld\n",
                 (long)snapshotA->cblkmin2d,
                 (long)snapshotB->cblkmin2d );
        diff++;
    }
    if ( snapshotA->cblkmax1d != snapshotB->cblkmax1d ) {
        fprintf( stderr,
                 "factor_diff structure mismatch: cblkmax1d %ld vs %ld\n",
                 (long)snapshotA->cblkmax1d,
                 (long)snapshotB->cblkmax1d );
        diff++;
    }
    if ( snapshotA->brownum != snapshotB->brownum ) {
        fprintf( stderr,
                 "factor_diff structure mismatch: brownum %ld vs %ld\n",
                 (long)snapshotA->brownum,
                 (long)snapshotB->brownum );
        diff++;
    }

    for ( cblknum = 0; cblknum < pastix_imin( snapshotA->cblknbr, snapshotB->cblknbr ); ++cblknum ) {
        const solver_cblk_snapshot_t *metaA = snapshotA->cblks + cblknum;
        const solver_cblk_snapshot_t *metaB = snapshotB->cblks + cblknum;
        pastix_int_t ncols;
        size_t       values;
        double       normfull;
        double       normlowr;
        double       normdiff;
        double       res;

        if ( ( metaA->gcblknum != metaB->gcblknum ) ||
             ( metaA->fcolnum  != metaB->fcolnum ) ||
             ( metaA->lcolnum  != metaB->lcolnum ) ||
             ( metaA->stride   != metaB->stride ) )
        {
            fprintf( stderr,
                     "factor_diff cblk mismatch[%ld]: gcblk=(%ld,%ld) cols=(%ld:%ld,%ld:%ld) stride=(%ld,%ld)\n",
                     (long)cblknum,
                     (long)metaA->gcblknum,
                     (long)metaB->gcblknum,
                     (long)metaA->fcolnum,
                     (long)metaA->lcolnum,
                     (long)metaB->fcolnum,
                     (long)metaB->lcolnum,
                     (long)metaA->stride,
                     (long)metaB->stride );
            diff++;
            continue;
        }

        ncols  = metaA->lcolnum - metaA->fcolnum + 1;
        values = (size_t)metaA->stride * (size_t)ncols;
        if ( values > work_count ) {
            double *tmp = realloc( work, values * sizeof( double ) );
            if ( tmp == NULL ) {
                free( work );
                return PASTIX_ERR_INTERNAL;
            }
            work = tmp;
            work_count = values;
        }

        memcpy( work,
                snapshotB->lvalues + metaB->offset,
                values * sizeof( double ) );

        normfull = LAPACKE_dlange_work( LAPACK_COL_MAJOR,
                                        'f',
                                        metaA->stride,
                                        ncols,
                                        snapshotA->lvalues + metaA->offset,
                                        metaA->stride,
                                        NULL );
        normlowr = LAPACKE_dlange_work( LAPACK_COL_MAJOR,
                                        'f',
                                        metaB->stride,
                                        ncols,
                                        snapshotB->lvalues + metaB->offset,
                                        metaB->stride,
                                        NULL );
        core_dgeadd( PastixNoTrans,
                     metaA->stride,
                     ncols,
                     -1.,
                     snapshotA->lvalues + metaA->offset,
                     metaA->stride,
                      1.,
                     work,
                     metaB->stride );
        normdiff = LAPACKE_dlange_work( LAPACK_COL_MAJOR,
                                        'M',
                                        metaB->stride,
                                        ncols,
                                        work,
                                        metaB->stride,
                                        NULL );
        res = ( normfull == 0. ) ? 0. : ( normdiff / ( normfull * eps ) );

        if ( normlowr == 0. ) {
            zero_cblk_count++;
        }

        if ( res > top_res[0] ) {
            top_res[2] = top_res[1];
            top_cblk[2] = top_cblk[1];
            top_res[1] = top_res[0];
            top_cblk[1] = top_cblk[0];
            top_res[0] = res;
            top_cblk[0] = cblknum;
        }
        else if ( res > top_res[1] ) {
            top_res[2] = top_res[1];
            top_cblk[2] = top_cblk[1];
            top_res[1] = res;
            top_cblk[1] = cblknum;
        }
        else if ( res > top_res[2] ) {
            top_res[2] = res;
            top_cblk[2] = cblknum;
        }

        if ( res > 10 ) {
            fprintf( stderr,
                     "KO on L: ||full(A)||_f=%e, ||comp(A)||_f=%e, ||comp(A)-full(A)||_0=%e, ||comp(A)-full(A)||_0 / (||full(A)||_2 * eps)=%e\n",
                     normfull,
                     normlowr,
                     normdiff,
                     res );
            fprintf( stderr, "CBLK %ld was not correctly compressed\n", (long)cblknum );
            if ( cblknum >= snapshotA->cblkmin2d ) {
                diff_2d_count++;
            }
            if ( first_diff_cblk < 0 ) {
                first_diff_cblk = cblknum;
                first_diff_res  = res;
            }
            diff++;
        }
    }

    fprintf( stderr,
             "factor_diff summary: diff_cblks=%ld zero_cuda_cblks=%ld diff_2d_cblks=%ld diff_1d_cblks=%ld first_diff_cblk=(%ld,%e) top_residual_cblks=[(%ld,%e),(%ld,%e),(%ld,%e)]\n",
             (long)diff,
             (long)zero_cblk_count,
             (long)diff_2d_count,
             (long)( diff - diff_2d_count ),
             (long)first_diff_cblk, first_diff_res,
             (long)top_cblk[0], top_res[0],
             (long)top_cblk[1], top_res[1],
             (long)top_cblk[2], top_res[2] );

    free( work );
    *diff_out = diff;
    return PASTIX_SUCCESS;
}

int
pastix_factor_snapshot_run( const char   *spec,
                            pastix_int_t  nb,
                            int           gpu_count,
                            int           scheduler,
                            const char   *snapshot_path )
{
    pastix_int_t      iparm[IPARM_SIZE];
    double            dparm[DPARM_SIZE];
    pastix_data_t    *pastix_data = NULL;
    spmatrix_t        spm;
    solver_snapshot_t snapshot = { 0 };
    char             *spec_copy = strdup( spec );
    char             *driver_arg = NULL;
    int               rc = PASTIX_SUCCESS;
    spm_driver_t      driver;

    if ( ( spec_copy == NULL ) || ( snapshot_path == NULL ) ) {
        free( spec_copy );
        return PASTIX_ERR_INTERNAL;
    }

    pastixInitParam( iparm, dparm );
    iparm[IPARM_SCHEDULER]     = scheduler;
    iparm[IPARM_GPU_NBR]       = gpu_count;
    iparm[IPARM_THREAD_NBR]    = 4;
    iparm[IPARM_FACTORIZATION] = PastixFactPOTRF;
    iparm[IPARM_MIN_BLOCKSIZE] = nb;
    iparm[IPARM_COMPRESS_WHEN] = PastixCompressNever;
    iparm[IPARM_VERBOSE]       = PastixVerboseNot;
    if ( scheduler == PastixSchedCUDASTF ) {
        iparm[IPARM_GLOBAL_ALLOCATION] = 1;
    }

    spmInit( &spm );
    pastixInit( &pastix_data, MPI_COMM_WORLD, iparm, dparm );

    if ( strncmp( spec_copy, "lap:", 4 ) != 0 ) {
        rc = PASTIX_ERR_BADPARAMETER;
        goto cleanup;
    }
    driver = SpmDriverLaplacian;
    driver_arg = spec_copy + 4;

    if ( spmReadDriver( driver, driver_arg, &spm ) != SPM_SUCCESS ) {
        rc = PASTIX_ERR_IO;
        goto cleanup;
    }
    if ( spm.flttype != SpmDouble ) {
        rc = PASTIX_ERR_BADPARAMETER;
        goto cleanup;
    }

    rc = pastix_task_analyze( pastix_data, &spm );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }

    fprintf( stderr,
             "factor_dump analyze[%s]: cblknbr=%ld bloknbr=%ld cblkmin2d=%ld cblkmax1d=%ld brownum=%ld\n",
             pastix_scheduler_getstr( scheduler ),
             (long)pastix_data->solvmatr->cblknbr,
             (long)pastix_data->solvmatr->bloknbr,
             (long)pastix_data->solvmatr->cblkmin2d,
             (long)pastix_data->solvmatr->cblkmax1d,
             (long)pastix_data->solvmatr->brownbr );

    rc = pastix_subtask_spm2bcsc( pastix_data, &spm );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }

    rc = pastix_subtask_bcsc2ctab( pastix_data );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }

    rc = pastix_subtask_sopalin( pastix_data );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }

#if defined(PASTIX_WITH_STARPU)
    /*
     * Force StarPU to gather both 1D cblk lcoeftab buffers and 2D sub-handles
     * back to the host coeftab before we read it. starpu_sparse_matrix_getoncpu
     * acquires every parent handle (read), starpu_sparse_matrix_destroy then
     * runs starpu_data_partition_clean_node(..., STARPU_MAIN_RAM) for the 2D
     * sub-handles and starpu_data_unregister for the 1D ones.
     *
     * starpu_zpotrf() pauses StarPU before returning. Resume so workers can
     * service the implicit acquire/copy-back work, then re-pause to match
     * the state expected by PaStiX finalization.
     *
     * Order matters: getoncpu and the cblk0_post / snapshot reads below need
     * cblk->handler[*] to still be live (so we can read interf->dataptr from
     * the StarPU interface, since cblk->lcoeftab is NOT the StarPU home buffer
     * for 1D cblks). starpu_sparse_matrix_destroy nulls cblk->handler, so it
     * is run AFTER the snapshot.
     */
    if ( ( scheduler == PastixSchedStarPU ) &&
         ( pastix_data->solvmatr->starpu_desc != NULL ) )
    {
        starpu_resume();
        starpu_sparse_matrix_getoncpu(
            (starpu_sparse_matrix_desc_t *)pastix_data->solvmatr->starpu_desc );
        starpu_task_wait_for_all();

    }
#endif

    rc = solver_snapshot_from_solver( pastix_data->solvmatr, &snapshot );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }

    rc = solver_snapshot_save( snapshot_path, &snapshot );

#if defined(PASTIX_WITH_STARPU)
    /* Now that the snapshot is on disk, tear down the StarPU descriptor and
     * re-pause so PaStiX finalization sees the runtime in the same state it
     * was in when starpu_zpotrf returned. */
    if ( ( scheduler == PastixSchedStarPU ) &&
         ( pastix_data->solvmatr->starpu_desc != NULL ) )
    {
        starpu_sparse_matrix_destroy(
            (starpu_sparse_matrix_desc_t *)pastix_data->solvmatr->starpu_desc );
        starpu_pause();
        free( pastix_data->solvmatr->starpu_desc );
        pastix_data->solvmatr->starpu_desc = NULL;
    }
#endif

cleanup:
    solver_snapshot_exit( &snapshot );
    spmExit( &spm );
    if ( pastix_data != NULL ) {
        pastixFinalize( &pastix_data );
    }
    free( spec_copy );
    return rc;
}

int
pastix_factor_snapshot_diff( const char   *snapshot_a_path,
                             const char   *snapshot_b_path,
                             pastix_int_t *diff_out )
{
    solver_snapshot_t snapshot_a = { 0 };
    solver_snapshot_t snapshot_b = { 0 };
    int               rc;

    if ( ( snapshot_a_path == NULL ) ||
         ( snapshot_b_path == NULL ) ||
         ( diff_out == NULL ) )
    {
        return PASTIX_ERR_BADPARAMETER;
    }

    rc = solver_snapshot_load( snapshot_a_path, &snapshot_a );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }
    rc = solver_snapshot_load( snapshot_b_path, &snapshot_b );
    if ( rc != PASTIX_SUCCESS ) {
        goto cleanup;
    }

    rc = solver_snapshot_diff( &snapshot_a, &snapshot_b, diff_out );

cleanup:
    solver_snapshot_exit( &snapshot_a );
    solver_snapshot_exit( &snapshot_b );
    return rc;
}
