/**
 * @file pastix_task_trace_key.h
 *
 * @brief Runtime-neutral sopalin task keys for trace replay.
 */
#ifndef _pastix_task_trace_key_h_
#define _pastix_task_trace_key_h_

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Identifier for each pastix sopalin codelet (precision-agnostic).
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
 * @brief Stable identifier for a submitted sopalin task.
 */
typedef struct {
    int     codelet_id;
    int64_t k0;
    int64_t k1;
    int64_t k2;
} pastix_task_key_t;

static inline pastix_task_key_t
pastix_task_key_make( int codelet_id,
                      int64_t k0,
                      int64_t k1,
                      int64_t k2 )
{
    pastix_task_key_t key;
    key.codelet_id = codelet_id;
    key.k0 = k0;
    key.k1 = k1;
    key.k2 = k2;
    return key;
}

#define PASTIX_KEY_CBLK_GEMMSP( _cblk_, _blok_, _fcblk_, _solvmtx_ )        \
    pastix_task_key_make( PASTIX_CL_CBLK_GEMMSP,                            \
                          (int64_t)(_cblk_)->gcblknum,                     \
                          (int64_t)((_blok_) - (_solvmtx_)->bloktab),      \
                          (int64_t)(_fcblk_)->gcblknum )

#define PASTIX_KEY_BLOK_GEMMSP( _blokA_, _blokB_, _blokC_, _solvmtx_ )      \
    pastix_task_key_make( PASTIX_CL_BLOK_GEMMSP,                            \
                          (int64_t)((_blokA_) - (_solvmtx_)->bloktab),     \
                          (int64_t)((_blokB_) - (_solvmtx_)->bloktab),     \
                          (int64_t)((_blokC_) - (_solvmtx_)->bloktab) )

#define PASTIX_KEY_BLOK_TRSMSP( _cblk_, _blok_, _coef_, _solvmtx_ )         \
    pastix_task_key_make( PASTIX_CL_BLOK_TRSMSP,                            \
                          (int64_t)(_cblk_)->gcblknum,                     \
                          (int64_t)((_blok_) - (_solvmtx_)->bloktab),      \
                          (int64_t)(_coef_) )

#define PASTIX_KEY_PANEL( _id_, _cblk_ )                                    \
    pastix_task_key_make( (_id_), (int64_t)(_cblk_)->gcblknum, -1, -1 )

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
    pastix_task_key_make( PASTIX_CL_CBLK_ADD,                               \
                          (int64_t)(_cblk_)->gcblknum,                     \
                          (int64_t)(_fcblk_)->gcblknum,                    \
                          (int64_t)(_side_) )

#define PASTIX_KEY_BLOK_ADD( _blok_, _fblok_, _side_, _solvmtx_ )           \
    pastix_task_key_make( PASTIX_CL_BLOK_ADD,                               \
                          (int64_t)((_blok_)  - (_solvmtx_)->bloktab),     \
                          (int64_t)((_fblok_) - (_solvmtx_)->bloktab),     \
                          (int64_t)(_side_) )

#define PASTIX_KEY_BLOK_SCALO( _cblk_, _blok_, _solvmtx_ )                  \
    pastix_task_key_make( PASTIX_CL_BLOK_SCALO,                             \
                          (int64_t)(_cblk_)->gcblknum,                     \
                          (int64_t)((_blok_) - (_solvmtx_)->bloktab),      \
                          -1 )

#ifdef __cplusplus
}
#endif

#endif /* _pastix_task_trace_key_h_ */
