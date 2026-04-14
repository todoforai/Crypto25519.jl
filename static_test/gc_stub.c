// Stubs for StaticCompiler on Julia 1.12
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

// GPUCompiler emits this for heap allocations it can't eliminate
void* gpu_gc_pool_alloc(uint64_t sz) {
    void* p = calloc(1, (size_t)sz);
    return p;
}
