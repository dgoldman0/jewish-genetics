// Included by integrate.py in the disposable copy of imputation_hmm.cpp.
// The upstream license is in UPSTREAM_LICENSE. Only the pilot sets PILOT_MODE.
#include <chrono>
#include <cstdio>
#include <stdexcept>
#include <cstring>

namespace experiment {
using Clock = std::chrono::steady_clock;
using Stamp = Clock::time_point;
static double elapsed(Stamp start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

// Small HIP module API subset. The host has the runtime without hipcc headers.
extern "C" {
    int hipInit(unsigned);
    int hipSetDevice(int);
    int hipModuleLoad(void **, const char *);
    int hipModuleUnload(void *);
    int hipModuleGetFunction(void **, void *, const char *);
    int hipModuleLaunchKernel(void *, unsigned, unsigned, unsigned, unsigned, unsigned, unsigned,
                              unsigned, void *, void **, void **);
    int hipMalloc(void **, size_t);
    int hipFree(void *);
    int hipHostRegister(void *, size_t, unsigned);
    int hipHostGetDevicePointer(void **, void *, unsigned);
    int hipHostUnregister(void *);
    int hipMemcpy(void *, const void *, size_t, int);
    int hipDeviceSynchronize();
}

static void ok(int code) {
    if (code) throw std::runtime_error("HIP runtime status " + std::to_string(code));
}

struct Buffer {
    void *data = nullptr;
    size_t size = 0;
    ~Buffer() { if (data) hipFree(data); }
    void reserve(size_t bytes) {
        if (size >= bytes) return;
        if (data) ok(hipFree(data));
        size = (bytes + 1048575) & ~size_t(1048575);
        ok(hipMalloc(&data, size));
    }
    void upload(const void *src, size_t bytes) {
        reserve(bytes);
        ok(hipMemcpy(data, src, bytes, 1));
    }
};

constexpr int B = 16;
struct Site {
    float e0, e1, addF, addB, stayF, stayB;
    int skip;
};
struct Pair { float x, y; };
static_assert(sizeof(Site) == 28 && sizeof(Pair) == 8);

struct Device {
    void *module = nullptr, *scan = nullptr, *posterior = nullptr;
    void *mapped = nullptr, *host = nullptr;
    size_t capacity = 0;
    Buffer sites, bits, edge, scale, out;
    Device() {
        const char *path = getenv("PILOT_KERNEL");
        if (!path) throw std::runtime_error("missing PILOT_KERNEL");
        ok(hipInit(0));
        ok(hipSetDevice(0));
        ok(hipModuleLoad(&module, path));
        ok(hipModuleGetFunction(&scan, module, "scan"));
        ok(hipModuleGetFunction(&posterior, module, "posterior"));
    }
    float *checkpoints(size_t bytes) {
        if (bytes > capacity) {
            if (host) {
                ok(hipHostUnregister(host));
                std::free(host);
                host = nullptr;
            }
            capacity = (bytes+4095) & ~size_t(4095);
            host = std::aligned_alloc(4096, capacity);
            if (!host) throw std::bad_alloc();
            ok(hipHostRegister(host, capacity, 2));
            ok(hipHostGetDevicePointer(&mapped, host, 0));
        }
        return static_cast<float *>(host);
    }
    ~Device() {
        if (host) {
            hipHostUnregister(host);
            std::free(host);
        }
        hipModuleUnload(module);
    }
};

struct Times {
    double setup = 0, cpu_scan = 0, io = 0, scan = 0, blocks = 0;
};

// Reproduce the normalizations in order. Only the state on entry to each
// block and one scalar per site need to cross to the device in mixed mode.
template<bool reverse>
static void walk(const Site *sites, const unsigned char *bits, int n, int m,
                 float *edge, float *scale) {
    alignas(32) float p[2048] = {};
    const int stride = (m + 7) / 8, count = m & ~7;
    const __m256i shifts = _mm256_set_epi32(31,30,29,28,27,26,25,24);
    float total = 1.0f;
    for (int j = 0; j < n; ++j) {
        const int i = reverse ? n - 1 - j : j;
        if (reverse ? (i % B == B - 1 || j == 0) : i % B == 0)
            std::memcpy(edge + (i / B) * m, p, sizeof(float) * m);
        const Site &s = sites[i];
        const float a = reverse ? s.addB : s.addF;
        const float b = (reverse ? s.stayB : s.stayF) / total;
        scale[i] = b;
        const auto x = _mm256_set1_ps(a), y = _mm256_set1_ps(b);
        auto sum = _mm256_setzero_ps();
        const unsigned char *row = bits + stride * i;
        if (s.skip) {
            for (int k = 0; k < count; k += 8) {
                auto q = _mm256_fmadd_ps(_mm256_load_ps(p+k), y, x);
                sum = _mm256_add_ps(sum, q);
                _mm256_store_ps(p+k, q);
            }
        } else {
            const auto e0 = _mm256_set1_ps(s.e0), e1 = _mm256_set1_ps(s.e1);
            for (int k = 0; k < count; k += 8) {
                auto mask = _mm256_sllv_epi32(_mm256_set1_epi32(row[k >> 3]), shifts);
                auto e = _mm256_blendv_ps(e0, e1, _mm256_castsi256_ps(mask));
                auto q = _mm256_mul_ps(_mm256_fmadd_ps(_mm256_load_ps(p+k), y, x), e);
                sum = _mm256_add_ps(sum, q);
                _mm256_store_ps(p+k, q);
            }
        }
        total = horizontal_add(sum);
        for (int k = count; k < m; ++k) {
            bool alt = row[k >> 3] & (128 >> (k & 7));
            p[k] = (p[k] * b + a) * (alt ? s.e1 : s.e0);
            total += p[k];
        }
        if (!j && s.skip) total = 1.0f;
    }
}

struct Workspace {
    std::vector<Site> sites;
    std::vector<Pair> result;
    std::vector<float> edge, scale;
    void calculate(conditioning_set *C, const float *emissions, const std::vector<bool>& flat,
                   bool mixed, bool paired_walk, bool direct, Times &times) {
        const unsigned char *bits = C->Hvar.bytes;
        int n = C->polymorphic_sites.size(), m = C->n_states;
        const int tiles = (n + B - 1) / B, stride = (m + 7) / 8;
        if (m <= 0 || m > 2048 || n <= 0 || n > 1000000 || stride * 8 != C->Hvar.n_cols)
            throw std::runtime_error("unsupported pilot dimensions");
        sites.resize(n);
        result.resize(n);
        for (int i = 0; i < n; ++i) {
            int id = C->polymorphic_sites[i];
            bool skip = flat[id] || C->lq_flag[id];
            sites[i] = {skip ? 1.f : emissions[2*id], skip ? 1.f : emissions[2*id+1],
                        (i ? C->t[i-1] : 1.f) / m, (i+1 < n ? C->t[i] : 1.f) / m,
                        i ? C->nt[i-1] : 0.f, i+1 < n ? C->nt[i] : 0.f, skip};
        }
        auto start = Clock::now();
        static thread_local Device d;
        float *checkpoint = nullptr;
        if (direct) checkpoint = d.checkpoints(size_t((C->n_tot_sites+B-1)/B) * 2 * 2048 * sizeof(float));
        times.setup = elapsed(start);
        const int count = tiles * m;
        if (mixed) {
            start = Clock::now();
            if (!direct) {
                edge.resize(2 * count);
                checkpoint = edge.data();
            }
            scale.resize(2 * n);
            if (paired_walk) {
                if (!__builtin_cpu_supports("avx512bitalg") || !__builtin_cpu_supports("avx512vl") ||
                    !__builtin_cpu_supports("avx512dq") || !__builtin_cpu_supports("avx512bw"))
                    throw std::runtime_error("paired AVX-512 unavailable");
                paired_scan(sites.data(), bits, n, m, checkpoint, scale.data());
            } else {
                walk<false>(sites.data(), bits, n, m, edge.data(), scale.data());
                walk<true>(sites.data(), bits, n, m, edge.data()+count, scale.data()+n);
            }
            times.cpu_scan = elapsed(start);
        }
        start = Clock::now();
        d.sites.upload(sites.data(), n*sizeof(Site));
        d.bits.upload(bits, n*stride);
        d.out.reserve(n*sizeof(Pair));
        if (mixed) {
            if (!direct) d.edge.upload(checkpoint, 2*count*sizeof(float));
            d.scale.upload(scale.data(), 2*n*sizeof(float));
        } else {
            d.edge.reserve(2*count*sizeof(float));
            d.scale.reserve(2*n*sizeof(float));
        }
        times.io = elapsed(start);
        void *address = direct ? d.mapped : d.edge.data;
        void *args[] = {&d.sites.data, &d.bits.data, &n, &m, &address, &d.scale.data, &d.out.data};
        if (!mixed) {
            start = Clock::now();
            ok(hipModuleLaunchKernel(d.scan, 2,1,1, 256,1,1, 0,nullptr,args,nullptr));
            ok(hipDeviceSynchronize());
            times.scan = elapsed(start);
        }
        start = Clock::now();
        ok(hipModuleLaunchKernel(d.posterior, (tiles+15)/16,1,1, 128,1,1, 0,nullptr,args,nullptr));
        ok(hipDeviceSynchronize());
        times.blocks = elapsed(start);
        start = Clock::now();
        ok(hipMemcpy(result.data(), d.out.data, n*sizeof(Pair), 2));
        times.io += elapsed(start);
    }
};

static void finish(conditioning_set *C, const std::vector<float> &HL, const std::vector<bool> &flat,
                   std::vector<float> &HP, const Workspace &ws) {
    // Restore the upstream likelihood adjustment. Fixed sites never leave the CPU.
    for (int l = int(C->polymorphic_sites.size())-1; l >= 0; --l) {
        auto i = C->polymorphic_sites[l];
        auto p = ws.result[l];
        if (!ws.sites[l].skip) {
            p.x /= ws.sites[l].e0;
            p.y /= ws.sites[l].e1;
        }
        float a = p.x*C->ee_imp + p.y*C->ed_imp;
        float b = p.x*C->ed_imp + p.y*C->ee_imp;
        if (!flat[i]) {
            a *= HL[2*i];
            b *= HL[2*i+1];
        }
        HP[2*i] = a/(a+b);
        HP[2*i+1] = b/(a+b);
    }
    for (unsigned i : C->monomorphic_sites) {
        float a = C->major_alleles[i] ? C->ed_imp : C->ee_imp;
        float b = C->major_alleles[i] ? C->ee_imp : C->ed_imp;
        if (!flat[i]) {
            a *= HL[2*i];
            b *= HL[2*i+1];
        }
        HP[2*i] = a/(a+b);
        HP[2*i+1] = b/(a+b);
    }
}
} // namespace experiment
