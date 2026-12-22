/* Fast 2-state Cotterman diploid-diploid IBD1 HMM for reference panel auditing.
 * Genotype encoding: 0 = hom ref, 1 = het, 2 = hom alt, 3 = missing.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
    int chrom;
    int bp_start;
    int bp_end;
    double cm_start;
    double cm_end;
    double length_cm;
    double max_gap_mb;
    double llr;
    int n_snps;
    int n_ibs0;
} DipSegOut;

/* Precompute per-SNP emission ratio e1(g1, g2) / e0(g1, g2) for all 9 genotype pairs. */
void precompute_dip_ratios(
    int n_snp,
    const double *af,
    double err_mix,
    double *ratio_lut /* length 9 * n_snp */
) {
    for (int i = 0; i < n_snp; i++) {
        double p = af[i];
        if (p < 0.005) p = 0.005;
        if (p > 0.995) p = 0.995;
        double q = 1.0 - p;
        double hwe[3] = {q * q, 2.0 * p * q, p * p};
        double p1[9] = {
            q * q * q,       p * q * q,       0.0,
            p * q * q,       p * q,           p * p * q,
            0.0,             p * p * q,       p * p * p
        };
        double *dst = ratio_lut + (size_t)i * 9;
        for (int g1 = 0; g1 < 3; g1++) {
            for (int g2 = 0; g2 < 3; g2++) {
                int k = g1 * 3 + g2;
                double e0 = hwe[g1] * hwe[g2];
                double e1 = (1.0 - err_mix) * p1[k] + err_mix * e0;
                dst[k] = (e0 > 1e-12) ? (e1 / e0) : 1.0;
            }
        }
    }
}

/* Scan one diploid-diploid pair across 22 chromosomes; return total clean IBD cM >= min_cm
 * and longest clean segment cM, plus count of segments >= min_cm. */
void scan_diploid_pair_summary(
    int n_snp,
    const int32_t *chr_off,   /* length 23 */
    const int32_t *bp,
    const double *cm,
    const uint8_t *ld_mask_excl, /* 1 if inside long-range LD mask */
    const double *t00,
    const double *t01,
    const double *t10,
    const double *t11,
    const double *ratio_lut,  /* length 9 * n_snp */
    const uint8_t *g1,
    const uint8_t *g2,
    double pi1,
    double post_thresh,
    double merge_gap_cm,
    double min_cm,
    double min_llr,
    double max_gap_mb_limit,
    double *out_total_cm,
    double *out_max_cm,
    int *out_n_segs
) {
    double total_cm = 0.0;
    double max_cm = 0.0;
    int n_segs = 0;

    /* Workspace sized to largest single chromosome */
    int max_c = 0;
    for (int c = 0; c < 22; c++) {
        int len = chr_off[c + 1] - chr_off[c];
        if (len > max_c) max_c = len;
    }
    double *a1 = (double *)malloc((size_t)max_c * sizeof(double));
    double *log_r = (double *)malloc((size_t)max_c * sizeof(double));
    double *post = (double *)malloc((size_t)max_c * sizeof(double));
    if (!a1 || !log_r || !post) {
        free(a1); free(log_r); free(post);
        *out_total_cm = 0.0; *out_max_cm = 0.0; *out_n_segs = 0;
        return;
    }

    for (int c = 0; c < 22; c++) {
        int off = chr_off[c];
        int end = chr_off[c + 1];
        int m = end - off;
        if (m < 20) continue;

        /* Forward pass normalized by e0 (so e0=1, e1=ratio) */
        double f0 = 1.0 - pi1;
        double f1 = pi1;
        for (int k = 0; k < m; k++) {
            int gi = off + k;
            uint8_t x = g1[gi], y = g2[gi];
            double r = 1.0;
            if (x < 3 && y < 3) {
                r = ratio_lut[(size_t)gi * 9 + x * 3 + y];
                log_r[k] = log(r);
            } else {
                log_r[k] = 0.0;
            }
            if (k > 0) {
                double nf0 = f0 * t00[gi] + f1 * t10[gi];
                double nf1 = f0 * t01[gi] + f1 * t11[gi];
                f0 = nf0;
                f1 = nf1;
            }
            f1 *= r;
            double s = f0 + f1;
            if (s > 0.0) {
                f0 /= s;
                f1 /= s;
            } else {
                f0 = 1.0;
                f1 = 0.0;
            }
            a1[k] = f1;
        }

        /* Backward pass */
        double b0 = 1.0, b1 = 1.0;
        post[m - 1] = a1[m - 1];
        for (int k = m - 2; k >= 0; k--) {
            int gi_next = off + k + 1;
            uint8_t x = g1[gi_next], y = g2[gi_next];
            double r_next = (x < 3 && y < 3) ? ratio_lut[(size_t)gi_next * 9 + x * 3 + y] : 1.0;
            double eb0 = b0;
            double eb1 = r_next * b1;
            double nb0 = t00[gi_next] * eb0 + t01[gi_next] * eb1;
            double nb1 = t10[gi_next] * eb0 + t11[gi_next] * eb1;
            double s = nb0 + nb1;
            if (s > 0.0) {
                b0 = nb0 / s;
                b1 = nb1 / s;
            } else {
                b0 = 1.0;
                b1 = 1.0;
            }
            double p0 = (1.0 - a1[k]) * b0;
            double p1v = a1[k] * b1;
            post[k] = (p0 + p1v > 0.0) ? (p1v / (p0 + p1v)) : 0.0;
        }

        /* Extract and merge segments with post >= post_thresh */
        int in_seg = 0;
        int cur_s = -1, cur_e = -1;
        int prev_s = -1, prev_e = -1;

        for (int k = 0; k <= m; k++) {
            int hit = (k < m && post[k] >= post_thresh);
            if (hit) {
                if (!in_seg) { cur_s = k; in_seg = 1; }
                cur_e = k;
            } else if (in_seg) {
                if (prev_s >= 0 && (cm[off + cur_s] - cm[off + prev_e]) <= merge_gap_cm) {
                    prev_e = cur_e;
                } else {
                    if (prev_s >= 0) {
                        double len_cm = cm[off + prev_e] - cm[off + prev_s];
                        if (len_cm >= min_cm) {
                            double llr = 0.0;
                            double max_gap = 0.0;
                            int prev_bp = -1;
                            int n_ld_excl = 0;
                            int n_call = 0;
                            for (int j = prev_s; j <= prev_e; j++) {
                                int gj = off + j;
                                if (ld_mask_excl[gj]) n_ld_excl++;
                                if (g1[gj] < 3 && g2[gj] < 3) {
                                    llr += log_r[j];
                                    n_call++;
                                    if (prev_bp >= 0) {
                                        double gap = (double)(bp[gj] - prev_bp) / 1e6;
                                        if (gap > max_gap) max_gap = gap;
                                    }
                                    prev_bp = bp[gj];
                                }
                            }
                            if (llr >= min_llr && max_gap < max_gap_mb_limit && n_call >= 40 && n_ld_excl * 4 < (prev_e - prev_s + 1)) {
                                total_cm += len_cm;
                                if (len_cm > max_cm) max_cm = len_cm;
                                n_segs++;
                            }
                        }
                    }
                    prev_s = cur_s;
                    prev_e = cur_e;
                }
                in_seg = 0;
            }
        }
        if (prev_s >= 0) {
            double len_cm = cm[off + prev_e] - cm[off + prev_s];
            if (len_cm >= min_cm) {
                double llr = 0.0;
                double max_gap = 0.0;
                int prev_bp = -1;
                int n_ld_excl = 0;
                int n_call = 0;
                for (int j = prev_s; j <= prev_e; j++) {
                    int gj = off + j;
                    if (ld_mask_excl[gj]) n_ld_excl++;
                    if (g1[gj] < 3 && g2[gj] < 3) {
                        llr += log_r[j];
                        n_call++;
                        if (prev_bp >= 0) {
                            double gap = (double)(bp[gj] - prev_bp) / 1e6;
                            if (gap > max_gap) max_gap = gap;
                        }
                        prev_bp = bp[gj];
                    }
                }
                if (llr >= min_llr && max_gap < max_gap_mb_limit && n_call >= 40 && n_ld_excl * 4 < (prev_e - prev_s + 1)) {
                    total_cm += len_cm;
                    if (len_cm > max_cm) max_cm = len_cm;
                    n_segs++;
                }
            }
        }
    }

    free(a1);
    free(log_r);
    free(post);
    *out_total_cm = total_cm;
    *out_max_cm = max_cm;
    *out_n_segs = n_segs;
}
