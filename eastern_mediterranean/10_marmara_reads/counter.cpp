// Three read subsets for chromosome 18. Coordinates in the HTSlib interface are zero-based.
#include <htslib/sam.h>
#include <cstdint>

extern "C" int count18(const char *file, int tid, int length, const uint8_t *panel,
                       uint16_t *out, uint64_t *totals) {
    samFile *fp = sam_open(file, "rb");
    if (!fp) return -1;
    sam_hdr_t *hdr = sam_hdr_read(fp);
    hts_idx_t *idx = sam_index_load(fp, file);
    if (!hdr || !idx) return -2;
    hts_itr_t *itr = sam_itr_queryi(idx, tid, 0, length);
    if (!itr) return -3;
    bam1_t *read = bam_init1();
    int prev = -1, status = 0, err = 0;
    while (!err && (status = sam_itr_next(fp, itr, read)) >= 0) {
        const auto &r = read->core;
        const auto end = bam_endpos(read);
        if (r.tid != tid || r.pos < prev || r.pos < 0 || end > length) { err=-4; break; }
        prev = r.pos;
        if (r.flag & BAM_FUNMAP) continue;
        ++totals[0];
        if (r.flag & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FQCFAIL|BAM_FDUP)) continue;
        if (r.qual < 30 || r.qual == 255) continue;
        if (r.flag & BAM_FPAIRED) { err=-5; break; }
        ++totals[1];
        auto *ops = bam_get_cigar(read);
        auto *seq = bam_get_seq(read);
        auto *qual = bam_get_qual(read);
        bool strict = r.qual>=35, beyond = true;
        for (unsigned k=0; k<r.n_cigar; ++k)
            if (bam_cigar_type(bam_cigar_op(ops[k]))!=3) strict=false;
        for (int j=r.pos; j<end && beyond; ++j) beyond = !panel[j];
        totals[2] += strict;
        totals[3] += beyond;
        int p = r.pos, q = 0;
        for (unsigned k=0; k<r.n_cigar; ++k) {
            int len = bam_cigar_oplen(ops[k]), type = bam_cigar_type(bam_cigar_op(ops[k]));
            if (type==3) for (int j=0; j<len; ++j) {
                const int b=q+j, edge=r.l_qseq-1-b;
                if (b<5 || edge<5 || qual[b]<30 || qual[b]==255) continue;
                const int a=bam_seqi(seq,b);
                const int ix=a==1 ? 0 : a==2 ? 1 : a==4 ? 2 : a==8 ? 3 : -1;
                if (ix<0) continue;
                auto *base = out+12*(p+j)+ix;
                if (*base==UINT16_MAX) { err=-6; break; }
                ++*base;
                ++totals[4];
                if (strict && b>=10 && edge>=10 && qual[b]>=35) {
                    ++base[4];
                    ++totals[5];
                }
                if (beyond) {
                    ++base[8];
                    ++totals[6];
                }
            }
            if (type & 1) q+=len;
            if (type & 2) p+=len;
        }
        if (q!=r.l_qseq) err=-7;
    }
    bam_destroy1(read);
    hts_itr_destroy(itr);
    hts_idx_destroy(idx);
    sam_hdr_destroy(hdr);
    if (sam_close(fp)<0 || status < -1) return -8;
    return err;
}
