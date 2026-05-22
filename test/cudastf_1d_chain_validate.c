#ifndef restrict
#define restrict __restrict__
#endif

#include <pastix.h>
#include <spm.h>

#include "common/common.h"
#include "bcsc/bcsc.h"
#include "blend/solver.h"
#include "cudastf/pastix_cudastf_internal.h"
#include "kernels/pastix_dcores.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct one_d_case_s {
    SolverCblk *cblk;
    SolverBlok *first_blok;
    SolverCblk *first_fcblk;
} one_d_case_t;

static size_t
cblk_element_count( const SolverCblk *cblk )
{
    const SolverBlok *fblok = cblk->fblokptr;
    const SolverBlok *lblok = cblk[1].fblokptr;

    if ( lblok->coefind == 0 ) {
        pastix_int_t nbrow = 0;
        const SolverBlok *blok;
        for ( blok = fblok; blok < lblok; ++blok ) {
            nbrow += blok_rownbr( blok );
        }
        return (size_t)nbrow * (size_t)cblk_colnbr( cblk );
    }
    return (size_t)lblok->coefind;
}

static int
compare_coefficients( const char   *label,
                      const double *expected,
                      const double *actual,
                      size_t        n )
{
    double max_abs = 0.0;
    size_t first_diff = n;
    size_t i;

    for ( i = 0; i < n; ++i ) {
        double diff = fabs( expected[i] - actual[i] );
        if ( diff > max_abs ) {
            max_abs = diff;
        }
        if ( ( diff > 1.0e-12 ) && ( first_diff == n ) ) {
            first_diff = i;
        }
    }

    if ( first_diff != n ) {
        fprintf( stderr,
                 "%s: first_diff=%zu expected=%g actual=%g max_abs=%g\n",
                 label,
                 first_diff,
                 expected[first_diff],
                 actual[first_diff],
                 max_abs );
        return 0;
    }

    printf( "%s: PASS max_abs=%g\n", label, max_abs );
    return 1;
}

static int
prepare_solver( pastix_data_t **pastix_data_out, spmatrix_t **spm_out )
{
    pastix_int_t   iparm[IPARM_SIZE];
    double         dparm[DPARM_SIZE];
    pastix_data_t *pastix_data = NULL;
    spmatrix_t    *spm = (spmatrix_t *)malloc( sizeof(spmatrix_t) );
    spmatrix_t     spm2;
    int            rc;

    if ( spm == NULL ) {
        return EXIT_FAILURE;
    }

    pastixInitParam( iparm, dparm );
    iparm[IPARM_VERBOSE]       = PastixVerboseNot;
    iparm[IPARM_FACTORIZATION] = PastixFactPOTRF;
    iparm[IPARM_COMPRESS_WHEN] = PastixCompressNever;
    iparm[IPARM_SCHEDULER]     = PastixSchedSequential;
    iparm[IPARM_THREAD_NBR]    = 1;
    iparm[IPARM_GPU_NBR]       = 1;
    iparm[IPARM_MIN_BLOCKSIZE] = 32;

    pastixInit( &pastix_data, MPI_COMM_WORLD, iparm, dparm );

    rc = spmReadDriver( SpmDriverLaplacian, "d:6:6:6:2", spm );
    if ( rc != SPM_SUCCESS ) {
        fprintf( stderr, "spmReadDriver failed rc=%d\n", rc );
        pastixFinalize( &pastix_data );
        free( spm );
        return EXIT_FAILURE;
    }

    rc = spmCheckAndCorrect( spm, &spm2 );
    if ( rc != 0 ) {
        spmExit( spm );
        *spm = spm2;
    }

    if ( spm->flttype == SpmPattern ) {
        spmGenFakeValues( spm );
    }

    rc = pastix_task_analyze( pastix_data, spm );
    if ( rc != PASTIX_SUCCESS ) {
        fprintf( stderr, "pastix_task_analyze failed rc=%d\n", rc );
        spmExit( spm );
        pastixFinalize( &pastix_data );
        free( spm );
        return EXIT_FAILURE;
    }

    rc = pastix_subtask_spm2bcsc( pastix_data, spm );
    if ( rc != PASTIX_SUCCESS ) {
        fprintf( stderr, "pastix_subtask_spm2bcsc failed rc=%d\n", rc );
        spmExit( spm );
        pastixFinalize( &pastix_data );
        free( spm );
        return EXIT_FAILURE;
    }

    rc = pastix_subtask_bcsc2ctab( pastix_data );
    if ( rc != PASTIX_SUCCESS ) {
        fprintf( stderr, "pastix_subtask_bcsc2ctab failed rc=%d\n", rc );
        spmExit( spm );
        pastixFinalize( &pastix_data );
        free( spm );
        return EXIT_FAILURE;
    }

    *pastix_data_out = pastix_data;
    *spm_out = spm;
    return EXIT_SUCCESS;
}

static int
find_1d_case( SolverMatrix *solvmtx, one_d_case_t *out )
{
    pastix_int_t k;

    for ( k = 0; k <= solvmtx->cblkmax1d; ++k ) {
        SolverCblk *cblk = solvmtx->cblktab + k;
        SolverBlok *blok;
        SolverBlok *lblk;

        if ( cblk->cblktype & ( CBLK_IN_SCHUR | CBLK_FANIN | CBLK_RECV | CBLK_TASKS_2D ) ) {
            continue;
        }

        blok = cblk->fblokptr + 1;
        lblk = cblk[1].fblokptr;
        if ( blok < lblk ) {
            out->cblk = cblk;
            out->first_blok = blok;
            out->first_fcblk = solvmtx->cblktab + blok->fcblknm;
            return 1;
        }
    }
    return 0;
}

static int
run_1d_chain_validation( pastix_data_t *pastix_data )
{
    SolverMatrix *solvmtx = pastix_data->solvmatr;
    one_d_case_t  one_d;
    double       *L;
    size_t        cblk_n;
    size_t        cblk_bytes;
    double       *cblk_original;
    double       *cblk_expected;
    double       *work;
    pastix_int_t  lwork;
    SolverBlok   *blok;
    SolverBlok   *lblk;
    int           step = 0;

    if ( !find_1d_case( solvmtx, &one_d ) ) {
        fprintf( stderr, "no 1D cblk case found\n" );
        return 0;
    }

    L = (double *)cblk_getdata( one_d.cblk, PastixLCoef );
    cblk_n = cblk_element_count( one_d.cblk );
    cblk_bytes = cblk_n * sizeof(double);
    lwork = solvmtx->gemmmax;

    cblk_original = (double *)malloc( cblk_bytes );
    cblk_expected = (double *)malloc( cblk_bytes );
    work = (double *)malloc( (size_t)lwork * sizeof(double) );
    if ( ( cblk_original == NULL ) || ( cblk_expected == NULL ) || ( work == NULL ) ) {
        free( cblk_original );
        free( cblk_expected );
        free( work );
        return 0;
    }

    memcpy( cblk_original, L, cblk_bytes );
    memcpy( cblk_expected, L, cblk_bytes );

    printf( "1D chain cblk=%ld first_fcblk=%ld cblkmax1d=%ld cblkmin2d=%ld\n",
            (long)one_d.cblk->gcblknum,
            (long)one_d.first_fcblk->gcblknum,
            (long)solvmtx->cblkmax1d,
            (long)solvmtx->cblkmin2d );

    memcpy( L, cblk_original, cblk_bytes );
    cpucblk_dpotrfsp1d_panel( solvmtx, one_d.cblk, L );
    memcpy( cblk_expected, L, cblk_bytes );

    memcpy( L, cblk_original, cblk_bytes );
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
    pastix_cudastf_task_cblk_dpotrfsp( one_d.cblk );
    pastix_cudastf_task_skeleton_end();
    if ( !compare_coefficients( "1d_edge0_panel", cblk_expected, L, cblk_n ) ) {
        free( cblk_original );
        free( cblk_expected );
        free( work );
        return 0;
    }

    blok = one_d.cblk->fblokptr + 1;
    lblk = one_d.cblk[1].fblokptr;
    for ( ; blok < lblk; ++blok ) {
        SolverCblk *fcblk = solvmtx->cblktab + blok->fcblknm;
        double     *C = (double *)cblk_getdata( fcblk, PastixLCoef );
        size_t      fcblk_n = cblk_element_count( fcblk );
        size_t      fcblk_bytes = fcblk_n * sizeof(double);
        double     *fcblk_original = (double *)malloc( fcblk_bytes );
        double     *fcblk_expected = (double *)malloc( fcblk_bytes );
        int         ok;

        if ( ( fcblk_original == NULL ) || ( fcblk_expected == NULL ) ) {
            free( fcblk_original );
            free( fcblk_expected );
            free( cblk_original );
            free( cblk_expected );
            free( work );
            return 0;
        }

        memcpy( L, cblk_expected, cblk_bytes );
        memcpy( fcblk_original, C, fcblk_bytes );
        cpucblk_dgemmsp( PastixLCoef,
                         PastixTrans,
                         one_d.cblk,
                         blok,
                         fcblk,
                         L,
                         L,
                         C,
                         work,
                         lwork,
                         &(solvmtx->lowrank) );
        memcpy( fcblk_expected, C, fcblk_bytes );
        memcpy( C, fcblk_original, fcblk_bytes );

        memcpy( L, cblk_expected, cblk_bytes );
        pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
        pastix_cudastf_task_cblk_dgemmsp_device( 0,
                                                 one_d.cblk,
                                                 blok,
                                                 fcblk,
                                                 PastixLCoef,
                                                 PastixLCoef,
                                                 PastixTrans,
                                                 1 );
        pastix_cudastf_task_skeleton_end();

        {
            char label[64];
            snprintf( label, sizeof(label), "1d_edge_gemm_%d_fcblk_%ld", step, (long)fcblk->gcblknum );
            ok = compare_coefficients( label, fcblk_expected, C, fcblk_n );
        }

        memcpy( C, fcblk_original, fcblk_bytes );
        free( fcblk_original );
        free( fcblk_expected );
        if ( !ok ) {
            free( cblk_original );
            free( cblk_expected );
            free( work );
            return 0;
        }
        step++;
    }

    memcpy( L, cblk_original, cblk_bytes );
    free( cblk_original );
    free( cblk_expected );
    free( work );
    return 1;
}

int
main( void )
{
    pastix_data_t *pastix_data = NULL;
    spmatrix_t    *spm = NULL;
    int            ok;

    if ( prepare_solver( &pastix_data, &spm ) != EXIT_SUCCESS ) {
        return EXIT_FAILURE;
    }

    ok = run_1d_chain_validation( pastix_data );

    spmExit( spm );
    free( spm );
    pastixFinalize( &pastix_data );
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
