/**
 * @file pastix_dcudastf.h
 *
 * PaStiX CUDASTF double-precision entry points.
 */
#ifndef _pastix_dcudastf_h_
#define _pastix_dcudastf_h_

struct sopalin_data_s;
typedef struct sopalin_data_s sopalin_data_t;

void cudastf_dpotrf( pastix_data_t  *pastix_data,
                     sopalin_data_t *sopalin_data );

#ifdef __cplusplus
extern "C" {
#endif
int  pastix_factor_snapshot_run( const char     *spec,
                                 pastix_int_t    nb,
                                 int             gpu_count,
                                 int             scheduler,
                                 const char     *snapshot_path );
int  pastix_factor_snapshot_diff( const char     *snapshot_a_path,
                                  const char     *snapshot_b_path,
                                  pastix_int_t   *diff_out );
#ifdef __cplusplus
}
#endif

#endif /* _pastix_dcudastf_h_ */
