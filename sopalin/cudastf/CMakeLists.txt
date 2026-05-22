###
# PaStiX CUDASTF backend
###
include(RulesPrecisions)

add_custom_target(cudastf_headers_tgt
  DEPENDS pastix_cudastf.h pastix_dcudastf.h pastix_cudastf_internal.h pastix_cudastf_internal.cuh cudastf_replay.hpp )

add_library(pastix_cudastf
  pastix_dcudastf.h
  cudastf_dpotrf.c
  cudastf_factor_diff.c
  cudastf_replay.cpp
  cudastf_task_skeleton.cpp)

set_property(TARGET pastix_cudastf PROPERTY CXX_STANDARD 17)

target_include_directories( pastix_cudastf PRIVATE
  $<BUILD_INTERFACE:${PASTIX_SOURCE_DIR}>
  $<BUILD_INTERFACE:${PASTIX_BINARY_DIR}>
  $<BUILD_INTERFACE:${PASTIX_SOURCE_DIR}/common>
  $<BUILD_INTERFACE:${PASTIX_SOURCE_DIR}/sopalin>
  $<BUILD_INTERFACE:${CUDA_INCLUDE_DIRS}>
  $<BUILD_INTERFACE:${PASTIX_CUDASTF_CCCL_ROOT}/libcudacxx/include>
  $<BUILD_INTERFACE:${PASTIX_CUDASTF_CCCL_ROOT}/cudax/include>
  $<BUILD_INTERFACE:${PASTIX_CUDASTF_CCCL_ROOT}/cub>
  $<BUILD_INTERFACE:${PASTIX_CUDASTF_CCCL_ROOT}/thrust> )

target_include_directories( pastix_cudastf PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}> )

target_link_libraries( pastix_cudastf PUBLIC
  pastix_kernels
  CUDA::CUDA
  CUDA::CUBLAS )

if(CUDA_CUDA_LIBRARY)
  target_link_libraries( pastix_cudastf PUBLIC ${CUDA_CUDA_LIBRARY} )
endif()

add_dependencies(pastix_cudastf
  sopalin_headers
  cudastf_headers_tgt)

install(EXPORT pastix_cudastfTargets
  NAMESPACE PASTIX::
  DESTINATION lib/cmake/pastix)

install(TARGETS pastix_cudastf
        EXPORT pastix_cudastfTargets
        ARCHIVE       DESTINATION lib
        LIBRARY       DESTINATION lib
        RUNTIME       DESTINATION bin
        PUBLIC_HEADER DESTINATION include)
