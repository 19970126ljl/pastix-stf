/**
 * @file pastix_cudastf.h
 *
 * @brief Internal CUDASTF sopalin backend entry points.
 */
#ifndef _pastix_cudastf_h_
#define _pastix_cudastf_h_

#include "common.h"
#include "sopalin/sopalin_data.h"

#ifdef __cplusplus
extern "C" {
#endif

void cudastf_zpotrf( pastix_data_t  *pastix_data,
                     sopalin_data_t *sopalin_data );

void pastix_cudastf_init( pastix_data_t *pastix );
void pastix_cudastf_finalize( pastix_data_t *pastix );

#ifdef __cplusplus
}
#endif

#endif /* _pastix_cudastf_h_ */
