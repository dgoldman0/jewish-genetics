// GLIMPSE2 engineering study. See UPSTREAM_LICENSE for the original algorithm.
// One checkpoint per 16 sites in each direction. No site-by-state output matrix.
constexpr int B = 16;
struct Site {
    float e0, e1, addF, addB, stayF, stayB;
    int skip;
};
struct Pair { float x, y; };

__device__ __forceinline__ int allele(const unsigned char *bits, int stride, int i, int k) {
    return (bits[i * stride + (k >> 3)] >> (7 - (k & 7))) & 1;
}

// Two independent groups. Each holds all the donor states for one direction.
// Only this variant changes the order of summation in the normalization.
extern "C" __global__ void scan(const Site *meta, const unsigned char *bits, int n, int m,
                               float *edge, float *scale) {
    constexpr int W = 256;
    __shared__ float sums[8];
    int rev = blockIdx.x, t = threadIdx.x;
    int stride = (m + 7) / 8;
    int steps = (n + B - 1) / B;
    float state[8] = {};
    float total = 1.0f;
    for (int j = 0; j < n; ++j) {
        int i = rev ? n - 1 - j : j;
        Site s = meta[i];
        bool checkpoint = rev ? i % B == B - 1 || j == 0 : i % B == 0;
        float a = rev ? s.addB : s.addF;
        float b = (rev ? s.stayB : s.stayF) / total;
        if (t == 0) scale[rev * n + i] = b;
        float sum = 0;
        #pragma unroll
        for (int u = 0; u < 8; ++u) {
            int k = t + W * u;
            if (k < m) {
                if (checkpoint) edge[(rev * steps + i / B) * m + k] = state[u];
                float e = allele(bits, stride, i, k) ? s.e1 : s.e0;
                state[u] = __builtin_fmaf(state[u], b, a) * e;
                sum += state[u];
            }
        }
        for (int d = 16; d; d >>= 1) sum += __shfl_xor(sum, d, 32);
        if (!(t & 31)) sums[t / 32] = sum;
        __syncthreads();
        float val = sums[t & 7];
        __syncthreads();
        for (int d = 4; d; d >>= 1) val += __shfl_xor(val, d, 8);
        total = (j == 0 && s.skip) ? 1.0f : val;
    }
}

// Match GLIMPSE2 horizontal_add exactly. Lane zero carries the result.
__device__ __forceinline__ float reduce8(float x) {
    x += __shfl_xor(x, 4, 8);
    x += __shfl_xor(x, 1, 8);
    return x + __shfl_xor(x, 2, 8);
}

// Eight lanes per independent block. Recompute both state sequences locally.
// CPU and GPU scans share this calculation and the final host normalization.
extern "C" __global__ void posterior(const Site *meta, const unsigned char *bits, int n, int m,
                                    const float *edge, const float *scale, Pair *out) {
    int id = blockIdx.x * blockDim.x + threadIdx.x;
    int tile = id / 8, lane = id & 7;
    int steps = (n + B - 1) / B, start = tile * B, stride = (m + 7) / 8;
    if (tile >= steps) return;
    int last = min(start + B, n) - 1;
    float left[B] = {}, right[B] = {}, alpha[B];
    int full = m & ~7;
    // The final short group follows the horizontal sum, just as in AVX2.
    for (int j = 0; j < m; j += 8) {
        int k = j + lane;
        if (j == full) {
            #pragma unroll
            for (int h = 0; h < B; ++h) {
                left[h] = reduce8(left[h]);
                right[h] = reduce8(right[h]);
            }
        }
        int iterations = j == full ? m - full : 1;
        for (int r = 0; r < iterations; ++r) {
            if (j == full) k = full + r;
            float f = edge[tile * m + k], b = edge[(steps + tile) * m + k];
            unsigned alleles = 0;
            #pragma unroll
            for (int h = 0; h < B; ++h) {
                int i = start + h;
                if (i <= last) {
                    int a = allele(bits, stride, i, k);
                    alleles |= a << h;
                    Site s = meta[i];
                    f = __builtin_fmaf(f, scale[i], s.addF) * (a ? s.e1 : s.e0);
                    alpha[h] = f;
                }
            }
            #pragma unroll
            for (int h = B - 1; h >= 0; --h) {
                int i = start + h;
                if (i <= last) {
                    int a = (alleles >> h) & 1;
                    Site s = meta[i];
                    float before = __builtin_fmaf(b, scale[n + i], s.addB);
                    b = before * (a ? s.e1 : s.e0);
                    float weight = i == n - 1 ? 1.0f : before;
                    float prev = a ? right[h] : left[h];
                    float next = j == full ? __builtin_fmaf(alpha[h], weight, prev)
                                           : prev + alpha[h] * weight;
                    if (a) right[h] = next;
                    else left[h] = next;
                }
            }
        }
    }
    #pragma unroll
    for (int h = 0; h < B; ++h) {
        if (full == m) {
            left[h] = reduce8(left[h]);
            right[h] = reduce8(right[h]);
        }
        if (!lane && start + h <= last) out[start+h] = {left[h], right[h]};
    }
}
