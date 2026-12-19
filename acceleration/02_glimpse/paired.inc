// Two independent AVX2 reduction chains in one AVX-512 register. Each half
// accumulates the original eight lanes in the same order as the CPU baseline.
__attribute__((target("avx512f,avx512dq,avx512vl,avx512bitalg,avx512bw")))
static void paired_scan(const Site *sites, const unsigned char *bits, int n, int m,
                        float *edge, float *scale) {
    alignas(64) __m512 p[256] = {};
    const int stride = (m + 7)/8, width = m/8, count = ((n + B - 1)/B) * m;
    const __m128i index = _mm_set_epi8(8,9,10,11,12,13,14,15,0,1,2,3,4,5,6,7);
    float left = 1, right = 1, tail[2][8] = {};
    for (int i = 0; i < n; ++i) {
        int j = n-1-i;
        if (i % B == 0) {
            float *f = edge + (i/B)*m;
            for (int u = 0; u < width; ++u) _mm256_storeu_ps(f+8*u, _mm512_castps512_ps256(p[u]));
            std::memcpy(f + 8*width, tail[0], (m%8)*sizeof(float));
        }
        if (i == 0 || j % B == B-1) {
            float *r = edge + count + (j/B)*m;
            for (int u = 0; u < width; ++u) _mm256_storeu_ps(r+8*u, _mm512_extractf32x8_ps(p[u],1));
            std::memcpy(r + 8*width, tail[1], (m%8)*sizeof(float));
        }
        const Site &f = sites[i], &r = sites[j];
        float x = scale[i] = f.stayF / left;
        float y = scale[n+j] = r.stayB / right;
        const auto a = _mm512_insertf32x8(_mm512_set1_ps(f.addF),_mm256_set1_ps(r.addB),1);
        const auto b = _mm512_insertf32x8(_mm512_set1_ps(x),_mm256_set1_ps(y),1);
        auto s = _mm512_setzero_ps();
        const auto *rowF = bits + i*stride, *rowR = bits + j*stride;
        if (f.skip && r.skip) {
            for (int u = 0; u < width; ++u) {
                p[u] = _mm512_fmadd_ps(p[u],b,a);
                s = _mm512_add_ps(s,p[u]);
            }
        } else {
            const auto e0 = _mm512_insertf32x8(_mm512_set1_ps(f.e0),_mm256_set1_ps(r.e0),1);
            const auto e1 = _mm512_insertf32x8(_mm512_set1_ps(f.e1),_mm256_set1_ps(r.e1),1);
            for (int u = 0; u < width; ++u) {
                auto word = _mm_set1_epi16(int(rowF[u]) + (int(rowR[u]) << 8));
                auto mask = _mm_bitshuffle_epi64_mask(word, index);
                auto e = _mm512_mask_blend_ps(mask,e0,e1);
                p[u] = _mm512_mul_ps(_mm512_fmadd_ps(p[u],b,a),e);
                s = _mm512_add_ps(s,p[u]);
            }
        }
        left = horizontal_add(_mm512_castps512_ps256(s));
        right = horizontal_add(_mm512_extractf32x8_ps(s,1));
        for (int k = 0; k < m%8; ++k) {
            auto e0 = (rowF[width] & (128 >> k)) ? f.e1 : f.e0;
            auto e1 = (rowR[width] & (128 >> k)) ? r.e1 : r.e0;
            tail[0][k] = (tail[0][k]*x + f.addF)*e0;
            tail[1][k] = (tail[1][k]*y + r.addB)*e1;
            left += tail[0][k];
            right += tail[1][k];
        }
        if (!i && f.skip) left = 1;
        if (!i && r.skip) right = 1;
    }
}
