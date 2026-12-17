/*
 * Standalone 2-state Forward-Backward IBD HMM for diploid modern vs. pseudo-haploid ancient genotypes.
 * Precomputed per-chromosome transitions with 10 cM block-quantile background theta estimation.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int chrom;
    int idx_start;
    int idx_end;
    int bp_start;
    int bp_end;
    int n_hmm_snps;
    int n_called_ld;
    double cm_start;
    double cm_end;
    double length_cm;
    double max_gap_mb;
    double peak_post;
    double mean_post;
    double llr_ibd;
} SegOut2;

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

double estimate_bg_theta_c(
    int n,
    const uint8_t *g_mod,
    const uint8_t *a_anc,
    const double *af,
    const int32_t *blk_id,
    int n_blks,
    double eps,
    double theta_cap
) {
    int is_dip = 0;
    for (int i = 0; i < n; ++i) {
        if (a_anc[i] == 1) { is_dip = 1; break; }
    }

    double *b_num = (double *)calloc((size_t)n_blks, sizeof(double));
    double *b_den = (double *)calloc((size_t)n_blks, sizeof(double));
    int *b_cnt = (int *)calloc((size_t)n_blks, sizeof(int));
    if (!b_num || !b_den || !b_cnt) {
        free(b_num); free(b_den); free(b_cnt);
        return 0.0;
    }

    int hom_cnt = 0;
    double tot_num = 0.0, tot_den = 0.0;
    double one_m_eps = 1.0 - eps;

    for (int i = 0; i < n; ++i) {
        uint8_t gm = g_mod[i];
        uint8_t aa = a_anc[i];
        if ((gm == 0 || gm == 2) && aa < 3) {
            double u = is_dip ? (0.5 * (double)aa) : ((aa == 2) ? 1.0 : 0.0);
            double p = af[i];
            double p_bg_h = (gm == 2) ? (one_m_eps * p + eps * (1.0 - p))
                                      : (one_m_eps * (1.0 - p) + eps * p);
            double match = (gm == 2) ? u : (1.0 - u);
            double num = match - p_bg_h;
            double den = one_m_eps - p_bg_h;
            int b = blk_id[i];
            b_num[b] += num;
            b_den[b] += den;
            b_cnt[b] += 1;
            tot_num += num;
            tot_den += den;
            hom_cnt += 1;
        }
    }

    double th = 0.0;
    if (hom_cnt >= 2000) {
        double *good = (double *)malloc((size_t)n_blks * sizeof(double));
        int ng = 0;
        if (good) {
            for (int b = 0; b < n_blks; ++b) {
                if (b_cnt[b] >= 40 && b_den[b] > 5.0) {
                    good[ng++] = b_num[b] / b_den[b];
                }
            }
            if (ng < 10) {
                th = (tot_den > 10.0) ? (tot_num / tot_den) : 0.0;
            } else {
                qsort(good, (size_t)ng, sizeof(double), cmp_double);
                double pos = 0.25 * (double)(ng - 1);
                int lo = (int)floor(pos);
                int hi = (int)ceil(pos);
                double frac = pos - (double)lo;
                th = good[lo] * (1.0 - frac) + good[hi] * frac;
            }
            free(good);
        }
    }

    free(b_num); free(b_den); free(b_cnt);
    if (th < 0.0) th = 0.0;
    if (th > theta_cap) th = theta_cap;
    return th;
}

static inline void compute_chr_emissions_2state(
    int len,
    const uint8_t *g_mod,
    const uint8_t *a_anc,
    const double *p_clip,
    int is_dip,
    double eps,
    double theta,
    double *e0,
    double *e1
) {
    double one_m_eps = 1.0 - eps;
    double one_m_th = 1.0 - theta;

    if (!is_dip) {
        for (int t = 0; t < len; ++t) {
            uint8_t gm = g_mod[t];
            uint8_t aa = a_anc[t];
            if (gm >= 3 || aa >= 3) {
                e0[t] = 1.0;
                e1[t] = 1.0;
                continue;
            }
            double p = p_clip[t];
            double q = 1.0 - p;
            int u1 = (aa == 2);
            double p_bg_u = u1 ? (one_m_eps * p + eps * q) : (one_m_eps * q + eps * p);
            double base = one_m_th * p_bg_u;
            double p0_same = theta * one_m_eps + base;
            double p0_diff = theta * eps + base;
            double p1_same = 0.5 * one_m_eps + 0.5 * p0_same;
            double p1_diff = 0.5 * eps + 0.5 * p0_diff;

            if (gm == 0 || gm == 2) {
                int same = (u1 == (gm == 2));
                e0[t] = same ? p0_same : p0_diff;
                e1[t] = same ? p1_same : p1_diff;
            } else {
                double p0_h = 0.5 * (p0_same + p0_diff);
                e0[t] = p0_h;
                e1[t] = 0.5 * (p1_same + p1_diff);
            }
        }
    } else {
        for (int t = 0; t < len; ++t) {
            uint8_t gm = g_mod[t];
            uint8_t aa = a_anc[t];
            if (gm >= 3 || aa >= 3) {
                e0[t] = 1.0;
                e1[t] = 1.0;
                continue;
            }
            double p = p_clip[t];
            double q = 1.0 - p;
            double p_bg_1 = one_m_eps * p + eps * q;
            double p_bg_0 = one_m_eps * q + eps * p;
            double p_a1_h1 = theta * one_m_eps + one_m_th * p_bg_1;
            double p_a1_h0 = theta * eps + one_m_th * p_bg_1;
            double p_a0_h1 = theta * eps + one_m_th * p_bg_0;
            double p_a0_h0 = theta * one_m_eps + one_m_th * p_bg_0;
            double p1_s_1 = 0.5 * one_m_eps + 0.5 * p_a1_h1;
            double p1_d_1 = 0.5 * eps + 0.5 * p_a1_h0;
            double p1_s_0 = 0.5 * one_m_eps + 0.5 * p_a0_h0;
            double p1_d_0 = 0.5 * eps + 0.5 * p_a0_h1;

            if (gm == 0 || gm == 2) {
                int h1 = (gm == 2);
                double p0_1 = h1 ? p_a1_h1 : p_a1_h0;
                double p0_0 = h1 ? p_a0_h1 : p_a0_h0;
                double q1_1 = h1 ? p1_s_1 : p1_d_1;
                double q1_0 = h1 ? p1_d_0 : p1_s_0;
                if (aa == 2) {
                    e0[t] = p0_1 * p0_1;
                    e1[t] = q1_1 * p0_1;
                } else if (aa == 0) {
                    e0[t] = p0_0 * p0_0;
                    e1[t] = q1_0 * p0_0;
                } else {
                    e0[t] = 2.0 * p0_1 * p0_0;
                    e1[t] = q1_1 * p0_0 + q1_0 * p0_1;
                }
            } else {
                double p0_1 = 0.5 * (p_a1_h1 + p_a1_h0);
                double p0_0 = 0.5 * (p_a0_h1 + p_a0_h0);
                double q1_1 = 0.5 * (p1_s_1 + p1_d_1);
                double q1_0 = 0.5 * (p1_s_0 + p1_d_0);
                if (aa == 2) {
                    e0[t] = p0_1 * p0_1;
                    e1[t] = q1_1 * p0_1;
                } else if (aa == 0) {
                    e0[t] = p0_0 * p0_0;
                    e1[t] = q1_0 * p0_0;
                } else {
                    e0[t] = 2.0 * p0_1 * p0_0;
                    e1[t] = q1_1 * p0_0 + q1_0 * p0_1;
                }
            }
        }
    }
}

static int decode_chr_segs_2state(
    int chrom,
    int off,
    int len,
    const int32_t *bp,
    const double *cm,
    const uint8_t *g_mod,
    const uint8_t *a_anc,
    const double *e0,
    const double *e1,
    const double *post1,
    double post_thresh,
    double merge_gap_cm,
    double min_cm,
    double min_llr_report,
    SegOut2 *out_segs,
    int max_segs,
    int cur_n
) {
    int cap_runs = 256;
    int *r_s = (int *)malloc((size_t)cap_runs * sizeof(int));
    int *r_e = (int *)malloc((size_t)cap_runs * sizeof(int));
    if (!r_s || !r_e) { free(r_s); free(r_e); return cur_n; }
    int n_runs = 0;

    int in_run = 0;
    int start = 0;
    for (int t = 0; t < len; ++t) {
        int above = (post1[t] >= post_thresh);
        if (above && !in_run) {
            in_run = 1;
            start = t;
        } else if (!above && in_run) {
            in_run = 0;
            if (n_runs == cap_runs) {
                cap_runs *= 2;
                r_s = (int *)realloc(r_s, (size_t)cap_runs * sizeof(int));
                r_e = (int *)realloc(r_e, (size_t)cap_runs * sizeof(int));
            }
            r_s[n_runs] = start;
            r_e[n_runs] = t - 1;
            n_runs++;
        }
    }
    if (in_run) {
        if (n_runs == cap_runs) {
            cap_runs *= 2;
            r_s = (int *)realloc(r_s, (size_t)cap_runs * sizeof(int));
            r_e = (int *)realloc(r_e, (size_t)cap_runs * sizeof(int));
        }
        r_s[n_runs] = start;
        r_e[n_runs] = len - 1;
        n_runs++;
    }

    if (n_runs == 0) {
        free(r_s); free(r_e);
        return cur_n;
    }

    int n_m = 0;
    for (int k = 0; k < n_runs; ++k) {
        int s = r_s[k];
        int e = r_e[k];
        if (n_m > 0) {
            int pe = r_e[n_m - 1];
            double gap = cm[s] - cm[pe];
            if (gap <= merge_gap_cm) {
                double sum_p = 0.0;
                for (int t = pe; t <= s; ++t) sum_p += post1[t];
                if (sum_p / (double)(s - pe + 1) >= 0.15) {
                    r_e[n_m - 1] = e;
                    continue;
                }
            }
        }
        r_s[n_m] = s;
        r_e[n_m] = e;
        n_m++;
    }

    for (int k = 0; k < n_m; ++k) {
        int s = r_s[k];
        int e = r_e[k];
        double cm_lo = cm[s];
        double cm_hi = cm[e];
        double l_cm = cm_hi - cm_lo;
        if (l_cm < min_cm) continue;

        double llr_any = 0.0, peak = 0.0, sum_p = 0.0;
        int n_called = 0, prev_bp = -1, max_gap_bp = 0;
        for (int t = s; t <= e; ++t) {
            if (post1[t] > peak) peak = post1[t];
            sum_p += post1[t];
            llr_any += log(e1[t] / e0[t]);
            if (g_mod[t] < 3 && a_anc[t] < 3) {
                n_called++;
                if (prev_bp >= 0) {
                    int g = bp[t] - prev_bp;
                    if (g > max_gap_bp) max_gap_bp = g;
                }
                prev_bp = bp[t];
            }
        }
        if (llr_any < min_llr_report) continue;
        if (cur_n < max_segs) {
            SegOut2 *o = &out_segs[cur_n++];
            int cnt = e - s + 1;
            o->chrom = chrom;
            o->idx_start = off + s;
            o->idx_end = off + e;
            o->bp_start = bp[s];
            o->bp_end = bp[e];
            o->n_hmm_snps = cnt;
            o->n_called_ld = n_called;
            o->cm_start = cm_lo;
            o->cm_end = cm_hi;
            o->length_cm = l_cm;
            o->max_gap_mb = (double)max_gap_bp / 1e6;
            o->peak_post = peak;
            o->mean_post = sum_p / (double)cnt;
            o->llr_ibd = llr_any;
        }
    }

    free(r_s); free(r_e);
    return cur_n;
}

int scan_2state_genome_c(
    int n_tot,
    const int32_t *chr_off,
    const int32_t *bp,
    const double *cm,
    const double *p_clip,
    const double *t00,
    const double *t01,
    const double *t10,
    const double *t11,
    const uint8_t *g_mod,
    const uint8_t *a_anc,
    double eps,
    double theta,
    double pi1,
    double post_thresh,
    double merge_gap_cm,
    double min_cm,
    double min_llr_report,
    SegOut2 *out_segs,
    int max_segs
) {
    int is_dip = 0;
    for (int i = 0; i < n_tot; ++i) {
        if (a_anc[i] == 1) { is_dip = 1; break; }
    }

    int max_len = 0;
    for (int c = 0; c < 22; ++c) {
        int l = chr_off[c + 1] - chr_off[c];
        if (l > max_len) max_len = l;
    }
    if (max_len <= 0) return 0;

    double *buf = (double *)malloc((size_t)max_len * 6 * sizeof(double));
    if (!buf) return -1;
    double *e0 = buf;
    double *e1 = e0 + max_len;
    double *a0 = e1 + max_len;
    double *a1 = a0 + max_len;
    double *sc = a1 + max_len;
    double *p1 = sc + max_len;

    int n_segs = 0;
    for (int c = 0; c < 22; ++c) {
        int off = chr_off[c];
        int len = chr_off[c + 1] - off;
        if (len <= 0) continue;

        compute_chr_emissions_2state(
            len, g_mod + off, a_anc + off, p_clip + off,
            is_dip, eps, theta, e0, e1
        );

        const double *ct00 = t00 + off;
        const double *ct01 = t01 + off;
        const double *ct10 = t10 + off;
        const double *ct11 = t11 + off;

        double v0 = (1.0 - pi1) * e0[0];
        double v1 = pi1 * e1[0];
        double s = v0 + v1;
        if (s <= 0.0) s = 1e-300;
        double inv_s = 1.0 / s;
        a0[0] = v0 * inv_s;
        a1[0] = v1 * inv_s;
        sc[0] = inv_s;

        for (int t = 1; t < len; ++t) {
            double p0_prev = a0[t - 1], p1_prev = a1[t - 1];
            v0 = (p0_prev * ct00[t] + p1_prev * ct10[t]) * e0[t];
            v1 = (p0_prev * ct01[t] + p1_prev * ct11[t]) * e1[t];
            s = v0 + v1;
            if (s <= 0.0) s = 1e-300;
            inv_s = 1.0 / s;
            a0[t] = v0 * inv_s;
            a1[t] = v1 * inv_s;
            sc[t] = inv_s;
        }

        double b0 = 1.0, b1 = 1.0;
        p1[len - 1] = a1[len - 1];
        for (int t = len - 2; t >= 0; --t) {
            int tp1 = t + 1;
            double eb0 = e0[tp1] * b0;
            double eb1 = e1[tp1] * b1;
            double isc = sc[tp1];
            b0 = (ct00[tp1] * eb0 + ct01[tp1] * eb1) * isc;
            b1 = (ct10[tp1] * eb0 + ct11[tp1] * eb1) * isc;
            double num = a1[t] * b1;
            double den = a0[t] * b0 + num;
            p1[t] = (den > 0.0) ? (num / den) : 0.0;
        }

        n_segs = decode_chr_segs_2state(
            c + 1, off, len, bp + off, cm + off, g_mod + off, a_anc + off,
            e0, e1, p1, post_thresh, merge_gap_cm, min_cm, min_llr_report,
            out_segs, max_segs, n_segs
        );
    }

    free(buf);
    return n_segs;
}
