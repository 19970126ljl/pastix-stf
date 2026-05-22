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
run_panel_potrf_check( pastix_data_t *pastix_data, SolverCblk *cblk )
{
    SolverMatrix *solvmtx = pastix_data->solvmatr;
    double       *L       = (double *)cblk_getdata( cblk, PastixLCoef );
    size_t        n       = cblk_element_count( cblk );
    size_t        bytes   = n * sizeof(double);
    double       *original;
    double       *expected;
    int           ok;

    original = (double *)malloc( bytes );
    expected = (double *)malloc( bytes );
    if ( ( original == NULL ) || ( expected == NULL ) ) {
        free( original );
        free( expected );
        return 0;
    }

    memcpy( original, L, bytes );
    solvmtx->nbpivots = 0;
    cpucblk_dpotrfsp1d_panel( solvmtx, cblk, L );
    memcpy( expected, L, bytes );

    memcpy( L, original, bytes );
    solvmtx->nbpivots = 0;
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
    pastix_cudastf_task_cblk_dpotrfsp( cblk );
    pastix_cudastf_task_skeleton_end();

    ok = compare_coefficients( "cblk_dpotrfsp_panel", expected, L, n );
    memcpy( L, original, bytes );
    free( original );
    free( expected );
    return ok;
}

static int
run_diag_potrf_check( pastix_data_t *pastix_data, SolverCblk *cblk )
{
    SolverMatrix *solvmtx = pastix_data->solvmatr;
    double       *L       = (double *)cblk_getdata( cblk, PastixLCoef );
    size_t        n       = cblk_element_count( cblk );
    size_t        bytes   = n * sizeof(double);
    double       *diag    = L + cblk->fblokptr->coefind;
    double       *original;
    double       *expected;
    int           ok;

    original = (double *)malloc( bytes );
    expected = (double *)malloc( bytes );
    if ( ( original == NULL ) || ( expected == NULL ) ) {
        free( original );
        free( expected );
        return 0;
    }

    memcpy( original, L, bytes );
    solvmtx->nbpivots = 0;
    cpucblk_dpotrfsp1d_potrf( solvmtx, cblk, diag );
    memcpy( expected, L, bytes );

    memcpy( L, original, bytes );
    solvmtx->nbpivots = 0;
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
    pastix_cudastf_task_diag_dpotrfsp( cblk );
    pastix_cudastf_task_skeleton_end();

    ok = compare_coefficients( "diag_dpotrfsp", expected, L, n );
    memcpy( L, original, bytes );
    free( original );
    free( expected );
    return ok;
}

static int
run_cblk_trsm_check( pastix_data_t *pastix_data, SolverCblk *cblk )
{
    SolverMatrix *solvmtx = pastix_data->solvmatr;
    SolverBlok   *blok   = cblk->fblokptr + 1;
    double       *L       = (double *)cblk_getdata( cblk, PastixLCoef );
    size_t        n       = cblk_element_count( cblk );
    size_t        bytes   = n * sizeof(double);
    double       *original;
    double       *expected;
    int           ok;

    if ( blok >= cblk[1].fblokptr ) {
        printf( "blok_dtrsmsp: SKIP no off-diagonal block\n" );
        return 1;
    }

    original = (double *)malloc( bytes );
    expected = (double *)malloc( bytes );
    if ( ( original == NULL ) || ( expected == NULL ) ) {
        free( original );
        free( expected );
        return 0;
    }

    memcpy( original, L, bytes );
    cpucblk_dpotrfsp1d_potrf( solvmtx, cblk, L + cblk->fblokptr->coefind );
    cpublok_dtrsmsp( PastixRight,
                     PastixLower,
                     PastixTrans,
                     PastixNonUnit,
                     cblk,
                     (pastix_int_t)( blok - cblk->fblokptr ),
                     L + cblk->fblokptr->coefind,
                     L + blok->coefind,
                     &(solvmtx->lowrank) );
    memcpy( expected, L, bytes );

    memcpy( L, original, bytes );
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
    pastix_cudastf_task_diag_dpotrfsp( cblk );
    pastix_cudastf_task_blok_dtrsmsp_device( 0,
                                             cblk,
                                             blok,
                                             PastixLCoef,
                                             PastixRight,
                                             PastixLower,
                                             PastixTrans,
                                             PastixNonUnit,
                                             1 );
    pastix_cudastf_task_skeleton_end();

    ok = compare_coefficients( "blok_dtrsmsp", expected, L, n );
    memcpy( L, original, bytes );
    free( original );
    free( expected );
    return ok;
}

static int
run_cblk_gemm_check( pastix_data_t *pastix_data, SolverCblk *cblk )
{
    SolverMatrix *solvmtx = pastix_data->solvmatr;
    SolverBlok   *blok   = cblk->fblokptr + 1;
    SolverCblk   *fcblk;
    double       *L;
    double       *C;
    size_t        cblk_n;
    size_t        fcblk_n;
    size_t        cblk_bytes;
    size_t        fcblk_bytes;
    double       *cblk_original;
    double       *fcblk_original;
    double       *expected;
    double       *work;
    pastix_int_t  lwork;
    int           ok;

    if ( blok >= cblk[1].fblokptr ) {
        printf( "cblk_dgemmsp: SKIP no off-diagonal block\n" );
        return 1;
    }

    fcblk = solvmtx->cblktab + blok->fcblknm;
    L = (double *)cblk_getdata( cblk, PastixLCoef );
    C = (double *)cblk_getdata( fcblk, PastixLCoef );
    cblk_n = cblk_element_count( cblk );
    fcblk_n = cblk_element_count( fcblk );
    cblk_bytes = cblk_n * sizeof(double);
    fcblk_bytes = fcblk_n * sizeof(double);
    lwork = solvmtx->gemmmax;

    cblk_original = (double *)malloc( cblk_bytes );
    fcblk_original = (double *)malloc( fcblk_bytes );
    expected = (double *)malloc( fcblk_bytes );
    work = (double *)malloc( (size_t)lwork * sizeof(double) );
    if ( ( cblk_original == NULL ) || ( fcblk_original == NULL ) ||
         ( expected == NULL ) || ( work == NULL ) ) {
        free( cblk_original );
        free( fcblk_original );
        free( expected );
        free( work );
        return 0;
    }

    memcpy( cblk_original, L, cblk_bytes );
    memcpy( fcblk_original, C, fcblk_bytes );
    cpucblk_dpotrfsp1d_panel( solvmtx, cblk, L );
    cpucblk_dgemmsp( PastixLCoef,
                     PastixTrans,
                     cblk,
                     blok,
                     fcblk,
                     L,
                     L,
                     C,
                     work,
                     lwork,
                     &(solvmtx->lowrank) );
    memcpy( expected, C, fcblk_bytes );

    memcpy( L, cblk_original, cblk_bytes );
    memcpy( C, fcblk_original, fcblk_bytes );
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
    pastix_cudastf_task_cblk_dpotrfsp( cblk );
    pastix_cudastf_task_cblk_dgemmsp_device( 0,
                                             cblk,
                                             blok,
                                             fcblk,
                                             PastixLCoef,
                                             PastixLCoef,
                                             PastixTrans,
                                             1 );
    pastix_cudastf_task_skeleton_end();

    ok = compare_coefficients( "cblk_dgemmsp_alias", expected, C, fcblk_n );
    memcpy( L, cblk_original, cblk_bytes );
    memcpy( C, fcblk_original, fcblk_bytes );
    free( cblk_original );
    free( fcblk_original );
    free( expected );
    free( work );
    return ok;
}

static SolverBlok *
find_blok_gemm_c( SolverCblk *fcblk, const SolverBlok *blokA )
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

    return fcblk->fblokptr + blok_mn;
}

static int
find_2d_blok_gemm_case( SolverMatrix *solvmtx,
                        SolverCblk  **cblk_out,
                        SolverCblk  **fcblk_out,
                        SolverBlok  **blokA_out,
                        SolverBlok  **blokB_out,
                        SolverBlok  **blokC_out )
{
    pastix_int_t k;

    for ( k = solvmtx->cblkmin2d; k < solvmtx->cblknbr; ++k ) {
        SolverCblk *cblk = solvmtx->cblktab + k;
        SolverBlok *blok;
        SolverBlok *lblk;

        if ( !( cblk->cblktype & CBLK_TASKS_2D ) ) {
            continue;
        }
        if ( cblk->cblktype & ( CBLK_IN_SCHUR | CBLK_FANIN | CBLK_RECV | CBLK_COMPRESSED ) ) {
            continue;
        }

        blok = cblk->fblokptr + 1;
        lblk = cblk[1].fblokptr;
        for ( ; blok < lblk; ++blok ) {
            SolverCblk *fcblk = solvmtx->cblktab + blok->fcblknm;
            SolverBlok *blokA;

            if ( !( fcblk->cblktype & CBLK_TASKS_2D ) ) {
                continue;
            }
            if ( fcblk->cblktype & ( CBLK_IN_SCHUR | CBLK_FANIN | CBLK_RECV | CBLK_COMPRESSED ) ) {
                continue;
            }

            for ( blokA = blok; blokA < lblk; ++blokA ) {
                SolverBlok *blokC = find_blok_gemm_c( fcblk, blokA );
                *cblk_out = cblk;
                *fcblk_out = fcblk;
                *blokA_out = blokA;
                *blokB_out = blok;
                *blokC_out = blokC;
                return 1;
            }
        }
    }
    return 0;
}

static int
run_blok_gemm_check( pastix_data_t *pastix_data )
{
    SolverMatrix *solvmtx = pastix_data->solvmatr;
    SolverCblk   *cblk = NULL;
    SolverCblk   *fcblk = NULL;
    SolverBlok   *blokA = NULL;
    SolverBlok   *blokB = NULL;
    SolverBlok   *blokC = NULL;
    double       *L;
    double       *C;
    size_t        cblk_n;
    size_t        fcblk_n;
    size_t        cblk_bytes;
    size_t        fcblk_bytes;
    double       *cblk_original;
    double       *fcblk_original;
    double       *expected;
    pastix_int_t  blok_mk;
    pastix_int_t  blok_nk;
    pastix_int_t  blok_mn;
    int           ok;

    if ( !find_2d_blok_gemm_case( solvmtx, &cblk, &fcblk, &blokA, &blokB, &blokC ) ) {
        printf( "blok_dgemmsp_alias: SKIP no 2D blok GEMM case\n" );
        return 1;
    }

    L = (double *)cblk_getdata( cblk, PastixLCoef );
    C = (double *)cblk_getdata( fcblk, PastixLCoef );
    cblk_n = cblk_element_count( cblk );
    fcblk_n = cblk_element_count( fcblk );
    cblk_bytes = cblk_n * sizeof(double);
    fcblk_bytes = fcblk_n * sizeof(double);
    blok_mk = (pastix_int_t)( blokA - cblk->fblokptr );
    blok_nk = (pastix_int_t)( blokB - cblk->fblokptr );
    blok_mn = (pastix_int_t)( blokC - fcblk->fblokptr );

    cblk_original = (double *)malloc( cblk_bytes );
    fcblk_original = (double *)malloc( fcblk_bytes );
    expected = (double *)malloc( fcblk_bytes );
    if ( ( cblk_original == NULL ) || ( fcblk_original == NULL ) || ( expected == NULL ) ) {
        free( cblk_original );
        free( fcblk_original );
        free( expected );
        return 0;
    }

    memcpy( cblk_original, L, cblk_bytes );
    memcpy( fcblk_original, C, fcblk_bytes );
    cpucblk_dpotrfsp1d_potrf( solvmtx, cblk, L + cblk->fblokptr->coefind );
    cpublok_dtrsmsp( PastixRight,
                     PastixLower,
                     PastixTrans,
                     PastixNonUnit,
                     cblk,
                     blok_nk,
                     L + cblk->fblokptr->coefind,
                     L + blokB->coefind,
                     &(solvmtx->lowrank) );
    cpublok_dgemmsp( PastixTrans,
                     cblk,
                     fcblk,
                     blok_mk,
                     blok_nk,
                     blok_mn,
                     L + blokA->coefind,
                     L + blokB->coefind,
                     C + blokC->coefind,
                     &(solvmtx->lowrank) );
    memcpy( expected, C, fcblk_bytes );

    memcpy( L, cblk_original, cblk_bytes );
    memcpy( C, fcblk_original, fcblk_bytes );
    pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
    pastix_cudastf_task_diag_dpotrfsp( cblk );
    pastix_cudastf_task_blok_dtrsmsp_device( 0,
                                             cblk,
                                             blokB,
                                             PastixLCoef,
                                             PastixRight,
                                             PastixLower,
                                             PastixTrans,
                                             PastixNonUnit,
                                             1 );
    pastix_cudastf_task_blok_dgemmsp_device( 0,
                                             cblk,
                                             fcblk,
                                             blokA,
                                             blokB,
                                             blokC,
                                             PastixLCoef,
                                             PastixLCoef,
                                             PastixTrans,
                                             1 );
    pastix_cudastf_task_skeleton_end();

    ok = compare_coefficients( "blok_dgemmsp_alias", expected, C, fcblk_n );
    memcpy( L, cblk_original, cblk_bytes );
    memcpy( C, fcblk_original, fcblk_bytes );
    free( cblk_original );
    free( fcblk_original );
    free( expected );
    return ok;
}

static int
prepare_solver( pastix_data_t **pastix_data_out,
                spmatrix_t    **spm_out,
                const char     *laplacian,
                pastix_int_t    min_blocksize,
                pastix_int_t    tasks2d_level,
                pastix_int_t    tasks2d_width )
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
    iparm[IPARM_MIN_BLOCKSIZE] = min_blocksize;
    iparm[IPARM_TASKS2D_LEVEL] = tasks2d_level;
    iparm[IPARM_TASKS2D_WIDTH] = tasks2d_width;

    pastixInit( &pastix_data, MPI_COMM_WORLD, iparm, dparm );

    rc = spmReadDriver( SpmDriverLaplacian, laplacian, spm );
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

int
main( void )
{
    pastix_data_t *pastix_data = NULL;
    spmatrix_t    *spm = NULL;
    SolverMatrix  *solvmtx;
    SolverCblk    *cblk;
    int            panel_ok;
    int            diag_ok;
    int            trsm_ok;
    int            gemm_ok;
    int            blok_gemm_ok = 1;

    if ( prepare_solver( &pastix_data, &spm, "d:6:6:6:2", 32, -1, 32 ) != EXIT_SUCCESS ) {
        return EXIT_FAILURE;
    }

    solvmtx = pastix_data->solvmatr;
    if ( ( solvmtx == NULL ) || ( solvmtx->cblknbr <= 0 ) ) {
        fprintf( stderr, "solver matrix has no cblk\n" );
        spmExit( spm );
        free( spm );
        pastixFinalize( &pastix_data );
        return EXIT_FAILURE;
    }

    cblk = solvmtx->cblktab;
    printf( "validating cblk=%ld width=%ld elements=%zu\n",
            (long)cblk->gcblknum,
            (long)cblk_colnbr( cblk ),
            cblk_element_count( cblk ) );

    panel_ok = run_panel_potrf_check( pastix_data, cblk );
    diag_ok  = run_diag_potrf_check( pastix_data, cblk );
    trsm_ok  = run_cblk_trsm_check( pastix_data, cblk );
    gemm_ok  = run_cblk_gemm_check( pastix_data, cblk );

    spmExit( spm );
    free( spm );
    pastixFinalize( &pastix_data );

    pastix_data = NULL;
    spm = NULL;
    if ( prepare_solver( &pastix_data, &spm, "d:16:16:16:2", 32, 10, 1 ) == EXIT_SUCCESS ) {
        printf( "validating forced-2D fixture cblknbr=%ld cblkmin2d=%ld cblkmax1d=%ld\n",
                (long)pastix_data->solvmatr->cblknbr,
                (long)pastix_data->solvmatr->cblkmin2d,
                (long)pastix_data->solvmatr->cblkmax1d );
        blok_gemm_ok = run_blok_gemm_check( pastix_data );
        spmExit( spm );
        free( spm );
        pastixFinalize( &pastix_data );
    }
    else {
        fprintf( stderr, "forced-2D fixture setup failed\n" );
        blok_gemm_ok = 0;
    }

    return ( panel_ok && diag_ok && trsm_ok && gemm_ok && blok_gemm_ok ) ? EXIT_SUCCESS : EXIT_FAILURE;
}
