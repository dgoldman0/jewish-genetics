// Count every callable position in a bounded GRCh37 interval, including invariant bases.
#include <htslib/sam.h>
#include <cstdint>

extern "C" int region(const char *file, int first, int last, uint16_t *depth, uint64_t *stats) {
    samFile *in = sam_open(file, "rb");
    if (!in) return -1;
    sam_hdr_t *head = sam_hdr_read(in);
    if (!head) { sam_close(in); return -2; }
    bam1_t *read = bam_init1();
    int64_t prev = -1;
    int status = 0, error = 0;
    while (!error && (status = sam_read1(in, head, read)) >= 0) {
        auto &r = read->core;
        if (r.tid != 8 || r.pos < prev || (r.flag & BAM_FPAIRED)) { error = -3; break; }
        prev = r.pos;
        ++stats[0];
        if ((r.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP))
                || r.qual < 30 || r.qual == 255 || r.pos >= last || bam_endpos(read) <= first) continue;
        ++stats[1];
        auto *cg = bam_get_cigar(read);
        auto *seq = bam_get_seq(read);
        auto *qual = bam_get_qual(read);
        int p = r.pos, q = 0;
        for (int k = 0; k < int(r.n_cigar); ++k) {
            int len = bam_cigar_oplen(cg[k]);
            int type = bam_cigar_type(bam_cigar_op(cg[k]));
            if (type == 3) {
                for (int j = 0; j < len; ++j) {
                    int pos = p+j, b = q+j;
                    if (pos < first || pos >= last || b < 5 || b >= r.l_qseq-5 ||
                        qual[b] < 30 || qual[b] == 255) continue;
                    int allele = bam_seqi(seq,b);
                    int idx = allele == 1 ? 0 : allele == 2 ? 1 : allele == 4 ? 2 : allele == 8 ? 3 : -1;
                    if (idx < 0) continue;
                    uint16_t &n = depth[(pos-first)*4+idx];
                    if (n == UINT16_MAX) { error = -4; break; }
                    ++n;
                    ++stats[2];
                }
            }
            if (type & 1) q += len;
            if (type & 2) p += len;
        }
        if (q != r.l_qseq) error = -5;
    }
    stats[3] = prev+1;
    bam_destroy1(read);
    sam_hdr_destroy(head);
    if (sam_close(in) < 0 || status < -1) return -6;
    return error;
}
