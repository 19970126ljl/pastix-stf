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

typedef struct minidag_case_s {
    SolverCblk *cblk;
    SolverCblk *fcblk;
    SolverBlok *blokA;
    SolverBlok *blokB;
    SolverBlok *blokC;
    pastix_int_t blok_mk;
    pastix_int_t blok_nk;
    pastix_int_t blok_mn;
} minidag_case_t;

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
find_minidag_case( SolverMatrix *solvmtx, minidag_case_t *out )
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
                out->cblk = cblk;
                out->fcblk = fcblk;
                out->blokA = blokA;
                out->blokB = blok;
                out->blokC = find_blok_gemm_c( fcblk, blokA );
                out->blok_mk = (pastix_int_t)( out->blokA - cblk->fblokptr );
                out->blok_nk = (pastix_int_t)( out->blokB - cblk->fblokptr );
                out->blok_mn = (pastix_int_t)( out->blokC - fcblk->fblokptr );
                return 1;
            }
        }
    }
    return 0;
}

static int
prepare_solver( pastix_data_t **pastix_data_out,
                spmatrix_t    **spm_out )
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
    iparm[IPARM_TASKS2D_LEVEL] = 10;
    iparm[IPARM_TASKS2D_WIDTH] = 1;

    pastixInit( &pastix_data, MPI_COMM_WORLD, iparm, dparm );

    rc = spmReadDriver( SpmDriverLaplacian, "d:16:16:16:2", spm );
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

static void
copy_region( double *dst, const double *src, size_t n )
{
    memcpy( dst, src, n * sizeof(double) );
}

static int
run_reference_edge( SolverMatrix        *solvmtx,
                    const minidag_case_t *dag,
                    int                  edge )
{
    double *L = (double *)cblk_getdata( dag->cblk, PastixLCoef );
    double *C = (double *)cblk_getdata( dag->fcblk, PastixLCoef );

    switch ( edge ) {
    case 0:
        cpucblk_dpotrfsp1d_potrf( solvmtx,
                                  dag->cblk,
                                  L + dag->cblk->fblokptr->coefind );
        return 1;
    case 1:
        cpublok_dtrsmsp( PastixRight,
                         PastixLower,
                         PastixTrans,
                         PastixNonUnit,
                         dag->cblk,
                         dag->blok_nk,
                         L + dag->cblk->fblokptr->coefind,
                         L + dag->blokB->coefind,
                         &(solvmtx->lowrank) );
        return 1;
    case 2:
        cpublok_dgemmsp( PastixTrans,
                         dag->cblk,
                         dag->fcblk,
                         dag->blok_mk,
                         dag->blok_nk,
                         dag->blok_mn,
                         L + dag->blokA->coefind,
                         L + dag->blokB->coefind,
                         C + dag->blokC->coefind,
                         &(solvmtx->lowrank) );
        return 1;
    case 3:
        cpucblk_dpotrfsp1d_potrf( solvmtx,
                                  dag->fcblk,
                                  C + dag->fcblk->fblokptr->coefind );
        return 1;
    default:
        return 0;
    }
}

static int
submit_cudastf_edge( const minidag_case_t *dag, int edge )
{
    switch ( edge ) {
    case 0:
        pastix_cudastf_task_diag_dpotrfsp( dag->cblk );
        return 1;
    case 1:
        pastix_cudastf_task_blok_dtrsmsp_device( 0,
                                                 dag->cblk,
                                                 dag->blokB,
                                                 PastixLCoef,
                                                 PastixRight,
                                                 PastixLower,
                                                 PastixTrans,
                                                 PastixNonUnit,
                                                 1 );
        return 1;
    case 2:
        pastix_cudastf_task_blok_dgemmsp_device( 0,
                                                 dag->cblk,
                                                 dag->fcblk,
                                                 dag->blokA,
                                                 dag->blokB,
                                                 dag->blokC,
                                                 PastixLCoef,
                                                 PastixLCoef,
                                                 PastixTrans,
                                                 1 );
        return 1;
    case 3:
        pastix_cudastf_task_diag_dpotrfsp( dag->fcblk );
        return 1;
    default:
        return 0;
    }
}

static int
run_minidag_validation( pastix_data_t *pastix_data )
{
    SolverMatrix  *solvmtx = pastix_data->solvmatr;
    minidag_case_t dag;
    double        *L;
    double        *C;
    size_t         cblk_n;
    size_t         fcblk_n;
    double        *cblk_original;
    double        *fcblk_original;
    double        *cblk_expected;
    double        *fcblk_expected;
    int            edge;
    int            ok = 1;

    if ( !find_minidag_case( solvmtx, &dag ) ) {
        fprintf( stderr, "no 2D mini-DAG case found\n" );
        return 0;
    }

    L = (double *)cblk_getdata( dag.cblk, PastixLCoef );
    C = (double *)cblk_getdata( dag.fcblk, PastixLCoef );
    cblk_n = cblk_element_count( dag.cblk );
    fcblk_n = cblk_element_count( dag.fcblk );

    printf( "mini-DAG cblk=%ld fcblk=%ld blok_mk=%ld blok_nk=%ld blok_mn=%ld\n",
            (long)dag.cblk->gcblknum,
            (long)dag.fcblk->gcblknum,
            (long)dag.blok_mk,
            (long)dag.blok_nk,
            (long)dag.blok_mn );

    cblk_original = (double *)malloc( cblk_n * sizeof(double) );
    fcblk_original = (double *)malloc( fcblk_n * sizeof(double) );
    cblk_expected = (double *)malloc( cblk_n * sizeof(double) );
    fcblk_expected = (double *)malloc( fcblk_n * sizeof(double) );
    if ( ( cblk_original == NULL ) || ( fcblk_original == NULL ) ||
         ( cblk_expected == NULL ) || ( fcblk_expected == NULL ) ) {
        free( cblk_original );
        free( fcblk_original );
        free( cblk_expected );
        free( fcblk_expected );
        return 0;
    }

    copy_region( cblk_original, L, cblk_n );
    copy_region( fcblk_original, C, fcblk_n );
    copy_region( cblk_expected, L, cblk_n );
    copy_region( fcblk_expected, C, fcblk_n );

    for ( edge = 0; edge < 4; ++edge ) {
        copy_region( L, cblk_expected, cblk_n );
        copy_region( C, fcblk_expected, fcblk_n );
        run_reference_edge( solvmtx, &dag, edge );
        copy_region( cblk_expected, L, cblk_n );
        copy_region( fcblk_expected, C, fcblk_n );

        copy_region( L, cblk_original, cblk_n );
        copy_region( C, fcblk_original, fcblk_n );
        pastix_cudastf_task_skeleton_begin_device( pastix_data, solvmtx, 0 );
        {
            int i;
            for ( i = 0; i <= edge; ++i ) {
                submit_cudastf_edge( &dag, i );
            }
        }
        pastix_cudastf_task_skeleton_end();

        if ( !compare_coefficients( edge == 0 ? "edge0_diag_potrf_cblk" :
                                    edge == 1 ? "edge1_blok_trsm_cblk" :
                                    edge == 2 ? "edge2_blok_gemm_fcblk" :
                                                "edge3_diag_potrf_fcblk",
                                    edge < 2 ? cblk_expected : fcblk_expected,
                                    edge < 2 ? L             : C,
                                    edge < 2 ? cblk_n        : fcblk_n ) ) {
            ok = 0;
            break;
        }
    }

    copy_region( L, cblk_original, cblk_n );
    copy_region( C, fcblk_original, fcblk_n );
    free( cblk_original );
    free( fcblk_original );
    free( cblk_expected );
    free( fcblk_expected );
    return ok;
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

    printf( "mini-DAG fixture cblknbr=%ld cblkmin2d=%ld cblkmax1d=%ld\n",
            (long)pastix_data->solvmatr->cblknbr,
            (long)pastix_data->solvmatr->cblkmin2d,
            (long)pastix_data->solvmatr->cblkmax1d );

    ok = run_minidag_validation( pastix_data );

    spmExit( spm );
    free( spm );
    pastixFinalize( &pastix_data );
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
