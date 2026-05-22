/**
 * @file pastix_cudastf_internal.cuh
 *
 * @brief C++ helpers for CUDASTF backend internals.
 */
#ifndef _pastix_cudastf_internal_cuh_
#define _pastix_cudastf_internal_cuh_

#include "cudastf/pastix_cudastf_internal.h"

namespace pastix_cudastf {

struct replay_entry {
    int                          device_id = -1;
    int                          worker_id = -1;
    pastix_cudastf_replay_arch_t arch = PastixCudastfReplayArchUnknown;
};

bool replay_enabled();
bool replay_debug_enabled();
bool replay_lookup( pastix_task_key_t key, replay_entry& entry );
void replay_load_from_env();

} // namespace pastix_cudastf

#endif /* _pastix_cudastf_internal_cuh_ */
