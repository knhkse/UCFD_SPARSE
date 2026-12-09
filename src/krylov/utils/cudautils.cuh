#pragma once

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cuda_runtime.h>


static inline size_t product(size_t a, size_t b)
{
    if (b && a > SIZE_MAX / b)
        UCFDRaiseError("allocation size overflow");
    return a * b;
}
static inline UCFDInt as_int(size_t n)
{
    if (n > INTMAX)
        
        UCFDRaiseError("32-bit BSR index / MPI count limit exceeded");
    return (UCFDInt)n;
}
static inline size_t bytes_real(size_t n)
{
    return product(n, sizeof(UCFDReal));
}
static inline size_t bytes_int(size_t n)
{
    return product(n, sizeof(UCFDInt));
}

static inline void *host_alloc(size_t count, size_t elem_size)
{
    void *p;
    product(count, elem_size);
    p = calloc(count ? count : 1, elem_size);
    if (!p)
        UCFDRaiseError("host allocation failed");
    return p;
}

#define HOST_ALLOC(type, count) ((type*)host_alloc((count), sizeof(type)))

/* Device memory allocation */
static inline void *device_alloc(size_t count, size_t elem_size)
{
    void *p = NULL;
    CUDACall(cudaMalloc(&p, product(count ? count : 1, elem_size)));
    return p;
}
static inline UCFDReal *device_alloc_real(size_t n)
{
    return (UCFDReal *)device_alloc(n, sizeof(UCFDReal));
}
static inline UCFDInt *device_alloc_int(size_t n)
{
    return (UCFDInt *)device_alloc(n, sizeof(UCFDInt));
}
static inline int grid(size_t work)
{
    size_t blocks = work / TPB + (work % TPB != 0);
    if (blocks > 65535)
        blocks = 65535; /* kernels use grid-stride loops */
    return (int)(blocks ? blocks : 1);
}
static inline UCFDInt *upload_int(const UCFDInt *src, size_t n)
{
    UCFDInt *p = device_alloc_int(n);
    if (n)
        CUDACall(cudaMemcpy(p, src, bytes_int(n), cudaMemcpyHostToDevice));
    return p;
}
static inline UCFDReal *upload_real(const UCFDReal *src, size_t n)
{
    UCFDReal *p = device_alloc_real(n);
    if (n)
        CUDACall(cudaMemcpy(p, src, bytes_real(n), cudaMemcpyHostToDevice));
    return p;
}
