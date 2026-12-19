// Included in the disposable copy of GLIMPSE2's phasing_hmm.cpp.
// The upstream MIT license accompanies the source in ../02_glimpse/UPSTREAM_LICENSE.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <immintrin.h>

namespace recheck {
// HIP module API, error checks and the reusable device buffer from the first prototype.
@RUNTIME@

struct Radeon {
    void *module = nullptr, *kernel = nullptr, *mapped = nullptr;
    float *host = nullptr;
    size_t capacity = 0;
    Buffer factors, result;

    Radeon() {
        const char *path = std::getenv("BOUNDARY_KERNEL");
        if (!path) throw std::runtime_error("missing boundary object");
        ok(hipInit(0));
        ok(hipSetDevice(0));
        ok(hipModuleLoad(&module, path));
        ok(hipModuleGetFunction(&kernel, module, "boundaries"));
    }
    void release() {
        if (host) {
            hipHostUnregister(host);
            std::free(host);
            host = nullptr;
        }
    }
    ~Radeon() { release(); hipModuleUnload(module); }

    void reserve(size_t bytes) {
        if (bytes <= capacity) return;
        if (bytes > 256u*1024*1024) throw std::runtime_error("pilot buffer limit");
        release();
        capacity = (bytes+8388607) & ~size_t(8388607);
        host = static_cast<float *>(std::aligned_alloc(4096, capacity));
        if (!host) throw std::bad_alloc();
        ok(hipHostRegister(host, capacity, 2));
        ok(hipHostGetDevicePointer(&mapped, host, 0));
    }

    void run(int segments, int states, const float *coeff, float *out) {
        if (!segments) return;
        size_t bytes = size_t(segments)*64*sizeof(float);
        factors.upload(coeff, size_t(segments)*9*sizeof(float));
        result.reserve(bytes);
        void *args[] = {&mapped, &factors.data, &states, &result.data};
        ok(hipModuleLaunchKernel(kernel, segments,1,1, 64,1,1, 0,nullptr,args,nullptr));
        ok(hipMemcpy(out, result.data, bytes, 2)); // blocking copy, same default stream
    }
};

static Radeon &device() {
    static thread_local Radeon dev;
    return dev;
}

// Compute all eight rows in a single donor traversal. GCC's upstream x86
// build uses fused multiply-add for both the affine step and the dot product.
__attribute__((target("avx512f,avx512vl")))
static void matrix(const float *left, const float *right, int n,
                   const float *coeff, float *out) {
    const auto keep = _mm256_set1_ps(coeff[8]);
    __m256 add[8], acc[8];
    #pragma GCC unroll 8
    for (int h=0; h<8; ++h) {
        add[h] = _mm256_set1_ps(coeff[h]);
        acc[h] = _mm256_setzero_ps();
    }
    for (int k=0; k<n; ++k) {
        auto r = _mm256_load_ps(right+8*k);
        #pragma GCC unroll 8
        for (int h=0; h<8; ++h) {
            auto w = _mm256_fmadd_ps(_mm256_set1_ps(left[8*k+h]), keep, add[h]);
            acc[h] = _mm256_fmadd_ps(w,r,acc[h]);
        }
    }
    for (int h=0; h<8; ++h) _mm256_storeu_ps(out+8*h,acc[h]);
}

// Keep both allele sums in registers. Only the sum selected by the
// reference allele is updated. Broadcast each bit most significant first.
__attribute__((target("avx512f,avx512vl")))
static void flat_site(const float *left, const float *right, int n, const unsigned char *bits,
                      const float *left_sum, const float *right_sum, float *out) {
    const auto one = _mm256_set1_ps(1.f), zero = _mm256_setzero_ps();
    const auto l = _mm256_div_ps(one,_mm256_load_ps(left_sum));
    const auto r = _mm256_div_ps(one,_mm256_load_ps(right_sum));
    auto a = zero, b = zero;
    for (int k=0; k<n; ++k) {
        __mmask8 mask = -int((bits[k>>3] >> (7-(k&7))) & 1);
        auto p = _mm256_mul_ps(_mm256_load_ps(right+8*k),r);
        auto q = _mm256_mul_ps(_mm256_load_ps(left+8*k),l);
        a = _mm256_mask3_fmadd_ps(p,q,a,~mask);
        b = _mm256_mask3_fmadd_ps(p,q,b,mask);
    }
    auto norm = _mm256_div_ps(b,_mm256_add_ps(a,b));
    _mm256_storeu_ps(out,_mm256_max_ps(zero,_mm256_min_ps(one,norm)));
}

static float total(const float *p) {
    float sum = 0;
    for (int i=0; i<8; ++i) sum += horizontal_add(_mm256_loadu_ps(p+8*i));
    return sum;
}

struct Trial {
    bool audit, gpu, fast;
    int n, boundaries, missing;
    int seen = 0, flats = 0;
    double prep = 0, flat_time = 0, matrix_time = 0, device_time = 0;
    unsigned long long entries = 0, different = 0, invalid = 0;
    float maximum = 0;
    std::vector<float> factors, gpu_out, baseline;

    Trial(int nstates, int segments, int nflat) :
        n(nstates), boundaries(segments-1), missing(nflat) {
        const auto start = Clock::now();
        std::string mode = getenv("REPHASE") ? getenv("REPHASE") : "control";
        audit = getenv("REPHASE_CHECK") && std::string(getenv("REPHASE_CHECK")) == "1";
        gpu = mode == "radeon";
        fast = gpu || mode == "vector";
        if ((!fast && mode != "control") || (audit && !fast) || n <= 0 || boundaries < 0)
            throw std::runtime_error("invalid trial");
        if (fast && (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512vl")))
            throw std::runtime_error("AVX-512F and VL required");
        if (gpu && boundaries) {
            device().reserve(size_t(boundaries)*n*16*sizeof(float));
            factors.resize(9*boundaries);
            gpu_out.resize(64*boundaries);
            if (audit) baseline.resize(65*boundaries);
        }
        prep = elapsed(start);
    }

    void compare(const float *test, const float *ref, int count) {
        entries += count;
        for (int k=0; k<count; ++k) {
            invalid += !std::isfinite(test[k]) || !std::isfinite(ref[k]);
            different += std::memcmp(test+k,ref+k,sizeof(float)) != 0;
            maximum = std::max(maximum,std::abs(test[k]-ref[k]));
        }
    }

    void capture(int s, const float *left, const float *right, const float *params) {
        float *p = device().host + size_t(s)*n*16;
        std::memcpy(p, left, n*8*sizeof(float));
        std::memcpy(p+8*n, right, n*8*sizeof(float));
        std::copy_n(params, 9, factors.data()+s*9);
    }

    void report() {
        if (seen != boundaries || flats != missing ||
            (audit && entries != size_t(boundaries)*65 + size_t(missing)*8))
            throw std::runtime_error("incomplete rephasing pass");
        std::fprintf(stderr,"\nREPHASE %d %d %d %llu %llu %llu %.9g %.9f %.9f %.9f %.9f\n",
                     n, boundaries, missing, entries, different, invalid, maximum,
                     prep, flat_time, matrix_time, device_time);
    }
};
} // namespace recheck
