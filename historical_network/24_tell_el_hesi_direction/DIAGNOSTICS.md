# Boundary and read diagnostics

These checks were added after the registered comparison of raw panel markers,
before scoring the new sequence counts. They cannot change the decision rules
in [the design](DESIGN.md).

The broad chromosome 4 positive control favored one shared copy in one of the
four full comparisons. Study 23's 25–34.883 cM bounds extend past the
[Study 14 three-person overlap](../14_norwich_network/outputs/norwich_loci_triples.tsv).
Repeat the same raw comparison over the original 11,285,331–17,224,345 bases
on chromosome 4, including both endpoints. Check for conflicting high-confidence
homozygotes among the three people under both boundaries and the opposite-copy
control. This distinguishes a boundary problem from a failure of the
single-allele comparison to recover the diploid result.

The registered chromosome 1 interval comes from the Norwich comparison.
The original Erfurt calls with Tell el-Hesi and Tell Masaikh intersect over
243,686,913–245,022,553 bases, leaving only part of that window in common.
Repeat the three pairwise sequence checks on their actual intersection.
Also report the same sequence scores for the two adjoining 2 cM stretches
in each original comparison. Keep the original error rates, trimming, marker
subsets and two reference panels. These overlapping diagnostics carry no new
claim of significance. Use the registered comparison windows only for the
registered tests.

For identity checks, show depth dependence at 1, 2, 3, 4 and 5 or more
unanimous reads per site. Rank each sample among all the public comparators
on the same non-target transversions at depth three or higher. A high rank
can diagnose a suspected label problem but cannot override the 99% and
100-site requirements. Single observations of a heterozygote can disagree
with a small set of reads from the same individual.
