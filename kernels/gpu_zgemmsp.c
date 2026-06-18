/**
 *
 * @file gpu_zgemmsp.c
 *
 * @copyright 2012-2024 Bordeaux INP, CNRS (LaBRI UMR 5800), Inria,
 *                      Univ. Bordeaux. All rights reserved.
 *
 * PaStiX GPU kernel routines
 *
 * @version 6.4.0
 * @author Mathieu Faverge
 * @author Pierre Ramet
 * @author Xavier Lacoste
 * @author Gregoire Pichon
 * @date 2024-07-05
 * @precisions normal z -> c d s
 *
 **/
#include "common.h"
#include "cblas.h"
#include "blend/solver.h"
#include "kernels_trace.h"
#include "pastix_zcuda.h"
#include "pastix_cuda.h"
#include <cublas_v2.h>
#include <cublasLt.h>    /* P5: cublasLt for capture-safe gemm (pre-resolved heuristic) */

static char transstr[3] = { 'N', 'T', 'C' };

/* P5: per-device cuBLASLt handles + workspaces (cublasLt handles are device-bound). */
#define MAX_LT_DEVICES 8
static cublasLtHandle_t s_ltHandles[MAX_LT_DEVICES] = {0};
static void            *s_ltWorks[MAX_LT_DEVICES]   = {0};
static size_t           s_ltWorkSz  = 32 * 1024 * 1024; /* 32 MB per device */

#if defined(PRECISION_d)
void pastix_cudastf_init_cublaslt( void )
{
    int ndev;
    cudaGetDeviceCount( &ndev );
    for ( int d = 0; d < ndev && d < MAX_LT_DEVICES; d++ ) {
        if ( s_ltHandles[d] == NULL ) {
            cudaSetDevice( d );
            cublasLtCreate( &s_ltHandles[d] );
            cudaMalloc( &s_ltWorks[d], s_ltWorkSz );
        }
    }
    cudaSetDevice(0);
}
#endif

static cublasLtHandle_t get_lt_handle( void )
{
    int dev;
    cudaGetDevice( &dev );
    if ( dev >= MAX_LT_DEVICES ) dev = 0;
    if ( s_ltHandles[dev] == NULL ) {
        cublasLtCreate( &s_ltHandles[dev] );
        cudaMalloc( &s_ltWorks[dev], s_ltWorkSz );
    }
    return s_ltHandles[dev];
}

/* P5: cublasLt gemm — resolves heuristic host-side, executes with pre-selected
 * algo + pre-allocated workspace. No cudaMallocAsync during capture. Descriptors
 * are host objects (malloc, not device alloc). Safe under stream capture. */
static inline void
cublaslt_zgemm( cublasOperation_t transa, cublasOperation_t transb,
                int M, int N, int K,
                const void *alpha, const void *A, int lda,
                const void *B, int ldb,
                const void *beta,  void *C, int ldc,
                cudaStream_t stream )
{
#if defined(PRECISION_z) || defined(PRECISION_c)
    cudaDataType dt = CUDA_C_64F;
#else
    cudaDataType dt = CUDA_R_64F;
#endif
    cublasComputeType_t ct = CUBLAS_COMPUTE_64F;
    cublasLtOrder_t     order = CUBLASLT_ORDER_COL;
    cublasLtMatmulDesc_t         desc  = NULL;
    cublasLtMatrixLayout_t       Adesc = NULL, Bdesc = NULL, Cdesc = NULL;
    cublasLtMatmulPreference_t   pref  = NULL;
    cublasLtMatmulHeuristicResult_t hr;
    int nr = 0;

    cublasLtMatmulDescCreate( &desc, ct, dt );
    cublasLtMatmulDescSetAttribute( desc, CUBLASLT_MATMUL_DESC_TRANSA, &transa, sizeof(transa) );
    cublasLtMatmulDescSetAttribute( desc, CUBLASLT_MATMUL_DESC_TRANSB, &transb, sizeof(transb) );

    cublasLtMatrixLayoutCreate( &Adesc, dt, (transa == CUBLAS_OP_N) ? M : K, (transa == CUBLAS_OP_N) ? K : M, lda );
    cublasLtMatrixLayoutSetAttribute( Adesc, CUBLASLT_MATRIX_LAYOUT_ORDER, &order, sizeof(order) );
    cublasLtMatrixLayoutCreate( &Bdesc, dt, (transb == CUBLAS_OP_N) ? K : N, (transb == CUBLAS_OP_N) ? N : K, ldb );
    cublasLtMatrixLayoutSetAttribute( Bdesc, CUBLASLT_MATRIX_LAYOUT_ORDER, &order, sizeof(order) );
    cublasLtMatrixLayoutCreate( &Cdesc, dt, M, N, ldc );
    cublasLtMatrixLayoutSetAttribute( Cdesc, CUBLASLT_MATRIX_LAYOUT_ORDER, &order, sizeof(order) );

    int dev; cudaGetDevice(&dev);
    cublasLtHandle_t ltH = get_lt_handle();
    void *ws = s_ltWorks[dev < MAX_LT_DEVICES ? dev : 0];

    cublasLtMatmulPreferenceCreate( &pref );
    cublasLtMatmulPreferenceSetAttribute( pref, CUBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &s_ltWorkSz, sizeof(s_ltWorkSz) );

    cublasLtMatmulAlgoGetHeuristic( ltH, desc, Adesc, Bdesc, Cdesc, Cdesc, pref, 1, &hr, &nr );
    if ( nr > 0 ) {
        cublasLtMatmul( ltH, desc, alpha, A, Adesc, B, Bdesc, beta, C, Cdesc,
                        C, Cdesc, &hr.algo, ws, s_ltWorkSz, stream );
    }

    cublasLtMatmulPreferenceDestroy( pref );
    cublasLtMatrixLayoutDestroy( Cdesc );
    cublasLtMatrixLayoutDestroy( Bdesc );
    cublasLtMatrixLayoutDestroy( Adesc );
    cublasLtMatmulDescDestroy( desc );
}

pastix_fixdbl_t
gpu_zgemmsp_fermi( const SolverMatrix    *solvmatr,
                   pastix_uplo_t          uplo,
                   pastix_trans_t         trans,
                   int                   *blocktab,
                   const SolverCblk      *cblk,
                   const SolverBlok      *blok,
                   SolverCblk            *fcblk,
                   const cuDoubleComplex *A,
                   const cuDoubleComplex *B,
                   cuDoubleComplex       *C,
                   cudaStream_t           stream )
{
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex mzone = make_cuDoubleComplex(-1.0, 0.0);
    cuDoubleComplex zone  = make_cuDoubleComplex( 1.0, 0.0);
#else
    double mzone = -1.0;
    double zone  =  1.0;
#endif

    pastix_int_t lda, ldb, ldc;
    pastix_int_t M, N, K, s;
    pastix_int_t blocknbr, fblocknbr;

    s = (uplo == PastixUpper) ? 1 : 0;

    M = cblk->stride - blok[s].coefind;
    N = blok_rownbr( blok );
    K = cblk_colnbr( cblk );

    lda = cblk->stride;
    ldb = lda;
    ldc = fcblk->stride;

    blocknbr  = cblk[1].fblokptr - blok;
    blocknbr -= s;
    fblocknbr = fcblk[1].fblokptr - fcblk[0].fblokptr;

    C = C + ldc * ( blok->frownum - fcblk->fcolnum );

    pastix_fermi_zgemmsp( 'N', transstr[trans - PastixNoTrans], M, N, K,
                          mzone, A + blok[s].coefind, lda,
                                 B + blok[0].coefind, ldb,
                          zone,  C, ldc,
                          blocknbr,  blocktab + 2 * ((blok+s)        - solvmatr->bloktab),
                          fblocknbr, blocktab + 2 * (fcblk->fblokptr - solvmatr->bloktab),
                          stream );

    return FLOPS_ZGEMM( M, N, K );
}

/**
 *******************************************************************************
 *
 * @brief Compute the updates associated to one off-diagonal block on a GPU.
 *
 *******************************************************************************
 *
 * @param[in] sideA
 *          Specify if A and C belong to the lower part, or to the upper part.
 *          If sideA == PastixLCoef, the contribution of:
 *          (block .. (cblk[1].fblokptr-1)) -by- block is computed and added to
 *          C, otherwise the contribution:
 *          (block+1 .. (cblk[1].fblokptr-1)) -by- block is computed and added
 *          to C.
 *          The pointer to the data structure that describes the panel from
 *          which we compute the contributions. Next column blok must be
 *          accessible through cblk[1].
 *
 * @param[in] trans
 *          Specify the transposition used for the B matrix. It has to be either
 *          PastixTrans or PastixConjTrans.
 *
 * @param[in] cblk
 *          The cblk structure to which block belongs to. The A and B pointers
 *          must be the coeftab of this column block.
 *          Next column blok must be accessible through cblk[1].
 *
 * @param[in] blok
 *          The block from which we compute the contributions.
 *
 * @param[inout] fcblk
 *          The pointer to the data structure that describes the panel on which
 *          we compute the contributions. The C pointer must be one of the
 *          coeftab from this fcblk. Next column blok must be accessible through
 *          fcblk[1].
 *
 * @param[in] A
 *          The pointer to the coeftab of the cblk.lcoeftab matrix storing the
 *          coefficients of the panel when the Lower part is computed,
 *          cblk.ucoeftab otherwise. Must be of size cblk.stride -by- cblk.width
 *
 * @param[in] B The pointer to the coeftab of the cblk.lcoeftab matrix storing
 *          the coefficients of the panel, if Symmetric/Hermitian cases or if
 *          upper part is computed; cblk.ucoeftab otherwise. Must be of size
 *          cblk.stride -by- cblk.width
 *
 * @param[inout] C
 *          The pointer to the fcblk.lcoeftab if the lower part is computed,
 *          fcblk.ucoeftab otherwise.
 *
 * @param[in] lowrank
 *          The structure with low-rank parameters.
 *
 * @param[in] stream
 *          The CUDA stream that will execute the kernel.
 *
 *******************************************************************************/
pastix_fixdbl_t
gpucblk_zgemmsp(       pastix_coefside_t  sideA,
                       pastix_trans_t     trans,
                 const SolverCblk        *cblk,
                 const SolverBlok        *blok,
                       SolverCblk        *fcblk,
                 const cuDoubleComplex   *A,
                 const cuDoubleComplex   *B,
                       cuDoubleComplex   *C,
                 const pastix_lr_t       *lowrank,
                       cudaStream_t       stream,
                       cublasHandle_t     handle )  /* P5: non-NULL -> cublasLt loop */
{
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex mzone = make_cuDoubleComplex(-1.0, 0.0);
    cuDoubleComplex zone  = make_cuDoubleComplex( 1.0, 0.0);
#else
    double mzone = -1.0;
    double zone  =  1.0;
#endif
    gemm_params_t params;
    const SolverBlok *iterblok;
    const SolverBlok *fblok;
    const SolverBlok *lblok;

    pastix_int_t stride, stridef, indblok;
    pastix_int_t N, K, max_m = 0;
    int i, shift, count, ldb;

    pastix_fixdbl_t time = kernel_trace_start( PastixKernelGEMMCblk2d2d );
    pastix_fixdbl_t flops = 0.;

    assert( !(cblk->cblktype  & CBLK_COMPRESSED) );
    assert( !(fcblk->cblktype & CBLK_COMPRESSED) );

    shift = (sideA == PastixUCoef) ? 1 : 0;

    stride  = cblk->stride;
    stridef = fcblk->stride;
    K = cblk_colnbr( cblk );

    /* First blok */
    indblok = blok->coefind;

    N = blok_rownbr( blok );

    /* Move B to the right pointer */
    B = B + indblok;
    ldb = (cblk->cblktype & CBLK_LAYOUT_2D) ? N : stride;

    /* Get the first block of the distant panel */
    fblok = fcblk->fblokptr;

    /* Get the last block to stop the iteration */
    lblok = cblk[1].fblokptr;
    count = (lblok - blok) - shift;

    /* P5: when handle != NULL (cudastf), use cublasLt per-pair loop instead of
     * batched. cublasLt resolves heuristic host-side → no cudaMallocAsync during
     * stream capture. When handle == NULL (starpu), keep the original batched path. */
    char tb = transstr[trans - PastixNoTrans];
    cublasOperation_t opb = (tb == 'T') ? CUBLAS_OP_T
                          : (tb == 'C') ? CUBLAS_OP_C : CUBLAS_OP_N;

    for (iterblok=blok+shift, i=0; iterblok<lblok; iterblok++, i++) {
        /* Find facing blok */
        while (!is_block_inside_fblock( iterblok, fblok ))
        {
            fblok++;
            assert( fblok < fcblk[1].fblokptr );
        }

        stridef = (fcblk->cblktype  & CBLK_LAYOUT_2D) ? blok_rownbr( fblok ) : stridef;

        if ( handle != NULL ) {
            pastix_int_t M = blok_rownbr( iterblok );
            const cuDoubleComplex *Aptr = A + iterblok->coefind;
            int lda = (cblk->cblktype & CBLK_LAYOUT_2D) ? (int)M : (int)stride;
            cuDoubleComplex *Cptr = C +
                fblok->coefind + iterblok->frownum - fblok->frownum +
                (blok->frownum - fcblk->fcolnum) * stridef;
            cublaslt_zgemm( CUBLAS_OP_N, opb,
                            (int)M, (int)N, (int)K,
                            &mzone, Aptr, lda, B, (int)ldb,
                            &zone, Cptr, (int)stridef,
                            stream );
        }
        else {
            params.p[i].M    = blok_rownbr( iterblok );
            params.p[i].Aptr = A + iterblok->coefind;
            params.p[i].lda  = (cblk->cblktype  & CBLK_LAYOUT_2D) ? params.p[i].M : stride;
            params.p[i].Cptr = C +
                fblok->coefind + iterblok->frownum - fblok->frownum +
                (blok->frownum - fcblk->fcolnum) * stridef;
            params.p[i].ldc  = stridef;

            max_m = pastix_imax( max_m, params.p[i].M);

            if (i+1 == MAX_BATCH_COUNT) {
                pastix_zgemm_vbatched_nt(
                    trans, N, K,
                    /* alpha  */  mzone,
                    /* B      */  B, ldb,
                    /* beta   */  zone,
                    max_m, MAX_BATCH_COUNT,
                    stream, params );

                /* Restart the loop */
                i = -1;
                count -= MAX_BATCH_COUNT;
                max_m = 0;
            }
        }
    }

    if ( handle == NULL && count > 0 ) {
        pastix_zgemm_vbatched_nt(
            trans, N, K,
            /* alpha  */  mzone,
            /* B      */  B, ldb,
            /* beta   */  zone,
            max_m, count,
            stream, params );
    }

#if defined(PASTIX_GENERATE_MODEL)
    cudaStreamSynchronize( stream );
#endif
    {
        pastix_int_t k = cblk_colnbr( cblk );
        pastix_int_t n = blok_rownbr( blok );
        pastix_int_t m = cblk->stride;

        m -= (cblk->cblktype & CBLK_LAYOUT_2D) ? blok->coefind / k : blok->coefind;
        m -= (sideA == PastixUCoef) ? blok_rownbr( blok ) : 0;

        flops = FLOPS_ZGEMM( m, n, k );
        kernel_trace_stop( blok->inlast, PastixKernelGEMMCblk2d2d, m, n, k, flops, time );
    }
    (void)lowrank;

    return flops;
}

/**
 *******************************************************************************
 *
 * @brief Compute the updates associated to one off-diagonal block on a GPU.
 *
 *******************************************************************************
 *
 *    C_l = C_l - A_l * op(B_s), with B_s = B_l, or B_u
 *  or
 *    C_u = C_u - A_u * op(B_s), with B_s = B_l, or B_u
 *
 *******************************************************************************
 *
 * @param[in] transB
 *          Specify wheter B should be used as PastixNoTrans, PastixTrans, or
 *          PastixConjTrans in the computations.
 *
 * @param[in] cblk
 *          The cblk structure to which block A and B belong to. The A and B
 *          pointers must be one of the [lu]coeftab of this column block.
 *          Next column blok must be accessible through cblk[1].
 *
 * @param[inout] fcblk
 *          The pointer to the data structure that describes the panel on which
 *          we compute the contributions. The C pointer must be one of the
 *          [lu]coeftab from this fcblk.
 *          Next column blok must be accessible through fcblk[1].
 *
 * @param[in] blok_mk
 *          Specify the index of the A block in the cblk column. This index is
 *          0-based for the diagonal block.
 *
 * @param[in] blok_nk
 *          Specify the index of the B block in the cblk column. This index is
 *          0-based for the diagonal block.
 *
 * @param[in] blok_mn
 *          Specify the index of the C block in the fcblk column. This index is
 *          0-based for the diagonal block.
 *
 * @param[in] A
 *          The pointer to the coeftab of the cblk.lcoeftab matrix storing the
 *          coefficients of the panel when the Lower part is computed,
 *          cblk.ucoeftab otherwise. Must be of size cblk.stride -by- cblk.width
 *
 * @param[in] B The pointer to the coeftab of the cblk.lcoeftab matrix storing
 *          the coefficients of the panel, if Symmetric/Hermitian cases or if
 *          upper part is computed; cblk.ucoeftab otherwise. Must be of size
 *          cblk.stride -by- cblk.width
 *
 * @param[inout] C
 *          The pointer to the fcblk.lcoeftab if the lower part is computed,
 *          fcblk.ucoeftab otherwise.
 *
 * @param[in] lowrank
 *          The structure with the low-rank parameters.
 *
 * @param[in] stream
 *          The CUDA stream that will execute the kernel.
 *
 *******************************************************************************/
static inline pastix_fixdbl_t
cuda_zgemmsp_block_frfr( pastix_trans_t         trans,
                         const SolverCblk      *cblk,
                         SolverCblk            *fcblk,
                         pastix_int_t           blok_mk,
                         pastix_int_t           blok_nk,
                         pastix_int_t           blok_mn,
                         const cuDoubleComplex *A,
                         const cuDoubleComplex *B,
                         cuDoubleComplex       *C,
                         cudaStream_t           stream,
                         cublasHandle_t         handle )  /* P5: non-NULL -> v2 API; NULL -> legacy default handle */
{
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex mzone = make_cuDoubleComplex(-1.0, 0.0);
    cuDoubleComplex zone  = make_cuDoubleComplex( 1.0, 0.0);
#else
    double mzone = -1.0;
    double zone  =  1.0;
#endif
    const SolverBlok *blokA, *blokB, *blokC;
    const SolverBlok *bA, *bB, *bC;
    const SolverBlok *fblokK, *lblokK;
    const SolverBlok *fblokN, *lblokN;

    const cuDoubleComplex *Aptr, *Bptr;
    cuDoubleComplex *Cptr;
    pastix_int_t M, N, K, lda, ldb, ldc, cblk_n, cblk_m;
    pastix_int_t full_m, full_n;
    size_t offsetA, offsetB, offsetC;

    pastix_fixdbl_t flops = 0.0;
    pastix_fixdbl_t time = kernel_trace_start( PastixKernelGEMMBlok2d2d );

    /* Both cblk and fcblk must be stored in 2D */
    assert( cblk->cblktype  & CBLK_LAYOUT_2D );
    assert( fcblk->cblktype & CBLK_LAYOUT_2D );

    /*
     * Blocs on column K
     */
    fblokK = cblk[0].fblokptr;
    lblokK = cblk[1].fblokptr;

    blokB = fblokK + blok_nk;
    offsetB = blokB->coefind;
    cblk_n = blokB->fcblknm;

    blokA = fblokK + blok_mk;
    offsetA = blokA->coefind;
    cblk_m = blokA->fcblknm;

    /**
     * Blocs on column N
     */
    fblokN = fcblk[0].fblokptr;
    lblokN = fcblk[1].fblokptr;

    blokC = fblokN + blok_mn;
    offsetC = blokC->coefind;
    assert( blokC->fcblknm == cblk_m );

    K = cblk_colnbr( cblk );
    full_m = 0;

    /* P5: always v2 API. If no explicit handle (starpu path), create one. */
    if ( handle == NULL ) {
        cublasCreate( &handle );
    }
    cublasSetStream( handle, stream );
    {
        char tb = transstr[trans - PastixNoTrans];
        cublasOperation_t opb = (tb == 'T') ? CUBLAS_OP_T
                              : (tb == 'C') ? CUBLAS_OP_C : CUBLAS_OP_N;
    bC = blokC;
    for (bA = blokA; (bA < lblokK) && (bA->fcblknm == cblk_m); bA++) {
        M = blok_rownbr(bA);
        Aptr = A + bA->coefind - offsetA;
        lda = M;
        full_m += M;

        /* Find facing C blok */
        while (!is_block_inside_fblock( bA, bC )) {
            bC++;
            assert( bC < lblokN );
        }

        Cptr = C + bC->coefind - offsetC;
        ldc = blok_rownbr(bC);

        full_n = 0;
        for (bB = blokB; (bB < lblokK) && (bB->fcblknm == cblk_n); bB++) {
            N       = blok_rownbr( bB );
            full_n += N;
            Bptr    = B + bB->coefind - offsetB;
            ldb     = N;

            cublasDgemm_v2( handle, CUBLAS_OP_N, opb,
                            (int)M, (int)N, (int)K,
                            &mzone, Aptr, (int)lda, Bptr, (int)ldb,
                            &zone, Cptr + (bA->frownum - bC->frownum)
                                        + (bB->frownum - fcblk->fcolnum) * ldc, (int)ldc );

            flops += FLOPS_ZGEMM( M, N, K );
        }
    }
    }

#if defined(PASTIX_GENERATE_MODEL)
    cudaStreamSynchronize( stream );
#endif
    kernel_trace_stop( blokB->inlast, PastixKernelGEMMBlok2d2d,
                       full_m, full_n, K, flops, time );

    (void)lblokN;
    return flops;
}

/**
 *******************************************************************************
 *
 * @brief Compute the CPU gemm associated to a couple of off-diagonal blocks.
 *
 *    C_l = C_l - A_l * op(B_s), with B_s = B_l, or B_u
 *  or
 *    C_u = C_u - A_u * op(B_s), with B_s = B_l, or B_u
 *
 *******************************************************************************
 *
 * @param[in] transB
 *          Specify wheter B should be used as PastixNoTrans, PastixTrans, or
 *          PastixConjTrans in the computations.
 *
 * @param[in] cblk
 *          The cblk structure to which block A and B belong to. The A and B
 *          pointers must be one of the [lu]coeftab of this column block.
 *          Next column blok must be accessible through cblk[1].
 *
 * @param[inout] fcblk
 *          The pointer to the data structure that describes the panel on which
 *          we compute the contributions. The C pointer must be one of the
 *          [lu]coeftab from this fcblk.
 *          Next column blok must be accessible through fcblk[1].
 *
 * @param[in] blok_mk
 *          Specify the index of the A block in the cblk column. This index is
 *          0-based for the diagonal block.
 *
 * @param[in] blok_nk
 *          Specify the index of the B block in the cblk column. This index is
 *          0-based for the diagonal block.
 *
 * @param[in] blok_mn
 *          Specify the index of the C block in the fcblk column. This index is
 *          0-based for the diagonal block.
 *
 * @param[in] A
 *          The pointer to the correct representation of A.
 *          - coeftab if the block is in full rank. Must be of size cblk.stride -by- cblk.width.
 *          - pastix_lr_block if the block is compressed.
 *
 * @param[in] B
 *          The pointer to the correct representation of B.
 *          - coeftab if the block is in full rank. Must be of size cblk.stride -by- cblk.width.
 *          - pastix_lr_block if the block is compressed.
 *
 * @param[in] C
 *          The pointer to the correct representation of C.
 *          - coeftab if the block is in full rank. Must be of size cblk.stride -by- cblk.width.
 *          - pastix_lr_block if the block is compressed.
 *
 * @param[in] lowrank
 *          The structure with the low-rank parameters.
 *
 *******************************************************************************/
pastix_fixdbl_t
gpublok_zgemmsp(       pastix_trans_t      transB,
                 const SolverCblk         *cblk,
                       SolverCblk         *fcblk,
                       pastix_int_t        blok_mk,
                       pastix_int_t        blok_nk,
                       pastix_int_t        blok_mn,
                 const void               *A,
                 const void               *B,
                       void               *C,
                 const pastix_lr_t        *lowrank,
                       cudaStream_t        stream,
                       cublasHandle_t       handle )  /* P5: non-NULL -> v2 API */
{
    (void)lowrank;
    if ( fcblk->cblktype & CBLK_COMPRESSED ) {
        if ( cblk->cblktype & CBLK_COMPRESSED ) {
            /* return cuda_zgemmsp_block_lrlr( transB, */
            /*                                 blok_mk, blok_nk, blok_mn, */
            /*                                 cblk, fcblk, */
            /*                                 A, B, C, lowrank ); */
            assert(0);
            return 0.; /* Avoids compilation and coverity warning */
        }
        else {
            /* return cuda_zgemmsp_block_frlr( transB, */
            /*                                 blok_mk, blok_nk, blok_mn, */
            /*                                 cblk, fcblk, */
            /*                                 A, B, C, lowrank ); */
            assert(0);
            return 0.; /* Avoids compilation and coverity warning */
        }
    }
    else {
        if ( cblk->cblktype & CBLK_COMPRESSED ) {
            assert(0);
            return 0.; /* Avoids compilation and coverity warning */
        }
        else {
            return cuda_zgemmsp_block_frfr( transB,
                                            cblk, fcblk,
                                            blok_mk, blok_nk, blok_mn,
                                            A, B, C,
                                            stream,
                                            handle );
        }
    }
}
