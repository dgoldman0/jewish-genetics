// Advance two independent chains in one register. See ../02_glimpse/UPSTREAM_LICENSE.
// Each lane sums the donors in the original order. The chain starting at the
// left end occupies lanes 0..7, and the chain starting at the right uses 8..15.
namespace recheck {
#define WIDE __attribute__((target("avx512f,avx512dq,avx512vl")))
struct alignas(32) Sums {
    float h[8], total;
    void save(__m256 v) {
        _mm256_store_ps(h,v);
        total = horizontal_add(v);
    }
};
struct Position { int first=-1, last=-1, flat=-1; };

WIDE static inline __m512 halves(__m256 a, __m256 b) {
    return _mm512_insertf32x8(_mm512_castps256_ps512(a),b,1);
}

template<bool front, bool back, bool flat>
WIDE static __m512 advance_pair(__m512 *state, int n, __m512 offset, __m512 keep,
                                __m512 ref, __m512 alt, const unsigned char *f, const unsigned char *b) {
    auto sum = _mm512_setzero_ps();
    for (int k=0; k<n; ++k) {
        auto prev = state[k];
        if constexpr (front || back) {
            auto x = _mm512_castps512_ps256(prev);
            auto y = _mm512_extractf32x8_ps(prev,1);
            if constexpr (front) x = _mm256_set1_ps(horizontal_add(x));
            if constexpr (back) y = _mm256_set1_ps(horizontal_add(y));
            prev = halves(x,y);
        }
        auto p = _mm512_fmadd_ps(prev,keep,offset);
        if constexpr (!flat) {
            unsigned bit = 128 >> (k&7);
            auto mask = ((f[k>>3]&bit) ? 0xff : 0) | ((b[k>>3]&bit) ? 0xff00 : 0);
            p = _mm512_mul_ps(p,_mm512_mask_blend_ps(mask,ref,alt));
        }
        state[k] = p;
        sum = _mm512_add_ps(sum,p);
    }
    return sum;
}

struct Twin {
    std::vector<Position> pos;
    std::vector<Sums> left, right;
    aligned_vector32<float> left_edges;
    std::vector<float> factors, transitions, values;
    double flat_time, matrix_time;
    int n, nb, nf;
    bool enabled = false, checking = false;
    unsigned long long checked, diff, bad;
    float largest;

    void compare(const float *p, const float *q, int count) {
        checked += count;
        for (int k=0; k<count; ++k) {
            diff += std::memcmp(p+k,q+k,4) != 0;
            bad += !std::isfinite(p[k]) || !std::isfinite(q[k]);
            largest = std::max(largest,std::abs(p[k]-q[k]));
        }
    }

    void row(int i, bool reverse, const float *sums, float sum) {
        const auto &s = reverse ? right[i] : left[i];
        compare(s.h,sums,8);
        compare(&s.total,&sum,1);
    }

    static __m256 emit(int type, bool hetero_alt, bool donor, float ratio, float init,
                       const std::vector<aligned_vector32<float>> &e0,
                       const std::vector<aligned_vector32<float>> &e1) {
        if (type == VAR_FLAT_HET) return _mm256_set1_ps(init);
        if (type == VAR_PEAK_HOM) return _mm256_set1_ps(hetero_alt != donor ? ratio : 1.f);
        return _mm256_load_ps((donor ? e1 : e0)[type].data());
    }

    WIDE void run(conditioning_set *c, const std::vector<signed char> &types,
                  const std::vector<bool> &alt, const std::vector<int> &abspos,
                  const std::vector<int> &rel, const std::vector<int> &segments,
                  const std::vector<aligned_vector32<float>> &e0,
                  const std::vector<aligned_vector32<float>> &e1,
                  float *saved, float *right_edges) {
        const int L = types.size();
        n = c->n_states;
        nb = int(segments.size())-1;
        if (!L || n<1 || n>2048 || nb<0) throw std::runtime_error("unsupported paired inputs");
        flat_time = matrix_time = 0;
        largest = 0;
        checked = diff = bad = 0;
        pos.assign(L, Position{});
        int k = 0;
        for (int s=0; s<=nb; ++s) {
            if (segments[s] <= 0 || k+segments[s]>L) throw std::runtime_error("invalid segment");
            pos[k].first = s;
            k += segments[s];
            pos[k-1].last = s;
        }
        if (k != L) throw std::runtime_error("incomplete segments");
        nf = 0;
        for (int i=0; i<L; ++i) if (types[i] == VAR_FLAT_HET) pos[i].flat = nf++;
        left.resize(L);
        right.resize(L);
        const size_t width = 8*n;
        left_edges.resize(nb*width);
        factors.resize(nb*9);
        values.resize(nf*8);
        transitions.resize(nb*65);
        alignas(64) __m512 state[2048] = {};
        alignas(32) float tmp[2][8*2048];
        const float mismatch = c->ed_phs/c->ee_phs;
        for (int i=0; i<L; ++i) {
            int j = L-1-i;
            bool cf = i && pos[i].first>=0, cb = i && pos[j].last>=0;
            auto add = _mm512_set1_ps(1.f), keep = _mm512_setzero_ps();
            if (i) {
                float tf = c->getTransition(abspos[i-1],abspos[i]);
                float tb = c->getTransition(abspos[j],abspos[j+1]);
                const Sums &x = left[i-1], &y = right[j+1];
                keep = halves(_mm256_set1_ps((1.f-tf)/x.total),_mm256_set1_ps((1.f-tb)/y.total));
                add = halves(_mm256_mul_ps(_mm256_load_ps(x.h),_mm256_set1_ps(tf/(n*x.total))),
                             _mm256_mul_ps(_mm256_load_ps(y.h),_mm256_set1_ps(tb/(n*y.total))));
            }
            float initial = i ? 1.f : 1.f/(8*n);
            auto ref = halves(emit(types[i],alt[i],false,mismatch,initial,e0,e1),
                              emit(types[j],alt[j],false,mismatch,initial,e0,e1));
            auto other = halves(emit(types[i],alt[i],true,mismatch,initial,e0,e1),
                                emit(types[j],alt[j],true,mismatch,initial,e0,e1));
            auto f = c->Hvar.rowBytes(rel[i]), b = c->Hvar.rowBytes(rel[j]);
            __m512 sum;
            if (cf && cb) sum = advance_pair<true,true,false>(state,n,add,keep,ref,other,f,b);
            else if (cf) sum = advance_pair<true,false,false>(state,n,add,keep,ref,other,f,b);
            else if (cb) sum = advance_pair<false,true,false>(state,n,add,keep,ref,other,f,b);
            else if (i && pos[i].flat>=0 && pos[j].flat>=0)
                sum = advance_pair<false,false,true>(state,n,add,keep,ref,other,f,b);
            else sum = advance_pair<false,false,false>(state,n,add,keep,ref,other,f,b);
            auto uniform = _mm256_set1_ps(1.f/8);
            left[i].save(!i && pos[i].flat>=0 ? uniform : _mm512_castps512_ps256(sum));
            right[j].save(!i && pos[j].flat>=0 ? uniform : _mm512_extractf32x8_ps(sum,1));
            int s = pos[i].last, t = pos[j].first;
            if (s>=0 && s<nb) {
                float *edge = left_edges.data()+s*width;
                for (int u=0; u<n; ++u) _mm256_store_ps(edge+8*u,_mm512_castps512_ps256(state[u]));
                float tr = c->getTransition(abspos[i],abspos[i+1]);
                for (int h=0; h<8; ++h)
                    factors[9*s+h] = (left[i].h[h]/left[i].total)*tr/n;
                factors[9*s+8] = (1.f-tr)/left[i].total;
            }
            if (t>0) {
                float *edge = right_edges+(t-1)*width;
                for (int u=0; u<n; ++u) _mm256_store_ps(edge+8*u,_mm512_extractf32x8_ps(state[u],1));
            }

            // The first arrival owns one row of scratch. A central site has
            // both rows now, and must be combined only once.
            if (pos[i].flat<0 && pos[j].flat<0) continue;
            const auto start = Clock::now();
            if (pos[i].flat>=0) {
                float *a = i<j ? saved+width*pos[i].flat : tmp[0];
                for (int u=0; u<n; ++u) _mm256_store_ps(a+8*u,_mm512_castps512_ps256(state[u]));
            }
            if (pos[j].flat>=0) {
                float *a = i<j ? saved+width*pos[j].flat : tmp[1];
                for (int u=0; u<n; ++u) _mm256_store_ps(a+8*u,_mm512_extractf32x8_ps(state[u],1));
            }
            if (i>=j && pos[i].flat>=0)
                flat_site(tmp[0], i==j ? tmp[1] : saved+width*pos[i].flat,n,f,
                          left[i].h,right[i].h,values.data()+pos[i].flat*8);
            if (i>j && pos[j].flat>=0)
                flat_site(saved+width*pos[j].flat,tmp[1],n,b,
                          left[j].h,right[j].h,values.data()+pos[j].flat*8);
            flat_time += elapsed(start);
        }
        const auto start = Clock::now();
        for (int s=0; s<nb; ++s) {
            float *p = transitions.data()+65*s;
            matrix(left_edges.data()+width*s,right_edges+width*s,n,factors.data()+9*s,p);
            p[64] = total(p);
        }
        matrix_time = elapsed(start);
    }

    void report() const {
        if (checking && checked != pos.size()*18 + size_t(nb)*65 + size_t(nf)*8)
            throw std::runtime_error("paired coverage");
        std::fprintf(stderr,"\nTWIN %zu %d\n", pos.size(),int(pos.size()%2 && pos[pos.size()/2].flat>=0));
        std::fprintf(stderr,"\nREPHASE %d %d %d %llu %llu %llu %.9g 0 %.9f %.9f 0\n",
                     n,nb,nf,checked,diff,bad,largest,flat_time,matrix_time);
    }
};
static thread_local Twin twin;
#undef WIDE
} // namespace recheck
