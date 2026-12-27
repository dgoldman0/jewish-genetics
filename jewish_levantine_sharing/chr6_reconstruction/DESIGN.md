# Which alleles could the four people have shared on chromosome 6?

Freeze the [original comparison](../README.md) at a07740d. Test whether
we can recover a single marker haplotype from the public data. A shared
copy, agreement at isolated sites on different copies, and errors in
genotype or phase can each explain compatibility at sparse markers.
The selection used both sets of sites. The second set can test a new
choice of copy, but supplies no independent discovery replication.

## Primary reconstruction

Use the inclusive GRCh37 interval 100,289,626–106,369,045 for R3359.SG
from Tell Masaikh, ROQ4 from Tàrrega and public Bray participants B0418
and B0462. Repeat on chromosome 4 at 11,285,331–17,224,345 for SB676.SG
from Norwich, ROQ2, B0265 and B0411, the previous positive comparison.
Preserve the historical sample register, Norwich damage masking and
the split between the original ancient marker map (2M) and other sites.

1. Align by position and alleles on the 1000 Genomes GRCh37 reference.
   Use the parent study's array alignment and additional nonambiguous
   markers. Require biallelic historical calls with maximum genotype
   probability at least 0.99. Check their dosage against the most likely
   genotype. Reproduce the earlier counts before interpreting results.
2. Use the discovery toolkit's diploid consensus on all four people, then
   on each pair separately. With all four called, a homozygote determines
   the only possible shared allele unless another rules it out. Leave four
   heterozygotes, conflicts and missing data unresolved. Record the base,
   reference and alternate alleles, position, marker set and transversion
   flag. Keep the two pairs' longer, less restrictive reconstructions
   separate. Test how much support remains at stricter probabilities and
   where both ancient specimens have direct single-allele observations.
3. Check the fixed reconstruction against B0324, the Bulgarian Sephardic
   comparator A0072 and Erfurt I13865.AG, separately. For Erfurt also
   report the previously observed overlap at 102,609,098–106,350,725.
   No comparator contributes to choosing an allele. A contradictory
   homozygote rules out exact agreement at a correctly genotyped site.
   Single observations from ancient DNA sample either copy.

## Test of statistical phase

Follow the [shared-copy experiment](../../jewish_founder_populations/06_shared_copies/).
Phase the two modern participants separately in Beagle 5.5 using the
remaining retained Bray panel, omitting B0324 on chromosome 6 and all
historical samples. Use 1 Mb on either side, the GRCh37 map, three
paired runs with the earlier fixed seeds, one thread per job and the
original missing masks. Use the toolkit phase review with each modern
focal person, the unphased partner and one historical single-allele
observation at a time as a diagnostic.

Choose one fixed pair of modern copies out of four by minimum differences
on the original modern sites shared with the historical marker map.
Require a unique minimum. Compare these copies on non-2M sites, pooled
and at transversions, against both single-copy swaps. The withheld sites
participate in phasing, never in choosing the copies. Require at least
95% agreement overall on those sites and fewer mismatches than either
swap on both sets in every run. At two modern heterozygotes propose a
base separately only when both copies agree across all three runs and
all three choices are unique. Test against the historical homozygotes
where available. Never use the historical calls to orient modern phase.

For each interval include 150 synthetic pairs made from three distinct
phased donors per pair in the European 1000 Genomes comparison panel
(IBS, TSI, CEU and GBR). Share one copy and vary the other, sampling
haplotypes without replacement and copying observed missing masks.
Compare with 150 mismatched pairings by rotating the second partner.
Report recovery of the known allele at double heterozygotes. Require
at least 80% positive recovery of the fixed pair test and at most 5%
positive mismatched controls in each interval, plus recovery of the
chromosome 4 comparison, before interpreting a pass on chromosome 6
as evidence for a continuous modern copy. Require at least 95% accuracy
among proposed double-heterozygote alleles in shared simulations for
both intervals to consider extending the conditional sequence with phase.
Otherwise report those proposals for diagnosis only.

The thresholds are operational checks on this experiment. The simulations
do not calibrate a population prevalence or the chance of discovery
after selection. Even accurate modern phase cannot establish uninterrupted
sharing by either historical person. Do not fill gaps with the reference,
assign a direction of inheritance, or update any network.
