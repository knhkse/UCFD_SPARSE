/**
 * @file        config.h
 * @brief       Header file for solver configuration
 * 
 */
#pragma once

#include <stdbool.h>
#include <stdint.h>
#include <float.h>
#include <inttypes.h>
#include <mpi.h>

/**
 * Integer type designation
 */
#if defined(UCFD_INT64)
    typedef int64_t UCFDInt;
    #define INTMAX INT64_MAX
#else
    typedef int32_t UCFDInt;
    #define INTMAX INT32_MAX
#endif

/**
 * Float type designation
 */
#if defined(UCFD_FLOAT32)
    typedef float UCFDReal;
    #define MPI_REALTYPE MPI_FLOAT
#else
    typedef double UCFDReal;
    #define MPI_REALTYPE MPI_DOUBLE
#endif

typedef int8_t UCFDInt8;
typedef bool UCFDBool;

/* Matrix inverse parameter */
#if !defined(PIVOT_TOL)
    #define PIVOT_TOL DBL_EPSILON
#endif

/**
 * Intel MKL configuration
 */
#if defined(USE_MKL)
    #include <mkl.h>
    #if defined(MKL_MEMTYPE_AGGRESIVE)
        #define MKL_MEMTYPE SPARSE_MEMORY_AGGRESSIVE
    #else
        #define MKL_MEMTYPE SPARSE_MEMORY_NONE
    #endif

    #if defined(UCFD_FLOAT32)
        #define mkl_create_csr mkl_sparse_s_create_csr
        #define mkl_create_bsr mkl_sparse_s_create_bsr
        #define mkl_spmv mkl_sparse_s_mv
        #define mkl_bsr_update mkl_sparse_s_update_values
    #else
        #define mkl_create_csr mkl_sparse_d_create_csr
        #define mkl_create_bsr mkl_sparse_d_create_bsr
        #define mkl_spmv mkl_sparse_d_mv
        #define mkl_bsr_update mkl_sparse_d_update_values
    #endif
#endif

/**
 * CUDA configuration
 * Import cuBLAS automatically
 * Currently, Krylov subspace methods for CUDA computation
 * require cuBLAS functions
 */
#if defined(__CUDACC__)
    #include <cuda_runtime.h>
    #include <cublas_v2.h>
    #include <cusparse.h>

    #if !defined(TPB)
        #define TPB 128         // Default Threads-per-block size
    #endif

    #if defined(UCFD_INT64)
        #define CUSPARSE_INTTYPE CUSPARSE_INDEX_64I
    #else
        #define CUSPARSE_INTTYPE CUSPARSE_INDEX_32I
    #endif

    #if defined(UCFD_FLOAT32)
        #define CUSPARSE_REALTYPE CUDA_R_32F
        typedef struct { float x, y; } real2;
    #else
        #define CUSPARSE_REALTYPE CUDA_R_64F
        #define real2 double2
    #endif
#endif

#if defined(DEBUG)
    #include <assert.h>
#endif
