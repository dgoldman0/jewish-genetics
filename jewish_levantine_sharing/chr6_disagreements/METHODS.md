# Evidence behind the chromosome 6 models

The [design](DESIGN.md) separates the comparison of mechanisms from the
subsequent checks of the identical genotypes and flanking alleles.
The six sites were already known. The results measure consequences of
specified assumptions, without a fresh significance test.

## Modern and historical comparisons

We reused the [public reconstruction](../chr6_reconstruction/METHODS.md)
at 8c14d8f, including the imputation threshold of 0.99, original missing
genotypes, reference orientation and three paired Beagle runs. Each
modern participant was phased without the other. The two jobs in each
pair used the same remaining Bray participants, so shared statistical errors remain
possible. The [historical sample records](outputs/samples.tsv) retain
the build, dates, assay, contamination measures and limitations. These
are autosomal observations in two people. No historical route or modern
population label is a genetic outcome of this analysis.

We counted differences between each of the four fixed pairs of copies.
When the chosen modern copies agree, a historical homozygote for the
other allele excludes that choice. The [fixed counts](outputs/copy_counts.tsv)
distinguish all jointly typed modern sites from the sites observed in
all four people. The [five scenarios](outputs/models.tsv) combine counts
on the original start through 100,403,514 and the rest. The shorter model
exempts Tell Masaikh from the first set only. Zero four-person conflicts
allows the requested allele in each genotype. It leaves unresolved whether
all the required bases sit on one physical chromosome in either burial.

The two-phased-person [Genetic Kinship review](outputs/toolkit.tsv) uses
the toolkit at 34c6adaa, with the frozen study 40 challenge parameters
for the PPS layout. It compares two phased modern participants and one
observed historical allele using non-CEU reference frequencies. We used
the same grid as the [earlier PDS comparison](../chr6_reconstruction/outputs/phase_review.tsv)
to isolate the effect of phasing the second modern person. Switching their
order and repeating three runs gave continuous sharing as the leading
pooled model for each historical person with both toolkit algorithms.
For Tell Masaikh the two pooled weights were 0.743 and 0.876. That
comparison contains 95 markers, including just one of the disputed six.
In Tàrrega the transversion-only rankings differ between the two algorithms.
Global rankings cannot settle which copies go together in this small part
of the interval. We did not use the newly recovered reads to change the
original marker map. The experimental whole-interval review and the
read-level tests therefore have different inputs.

## Linkage and reference patterns

Across the [5,008 phased 1000 Genomes chromosomes](outputs/patterns.tsv),
1,690 carry CTTAGA and 29 carry TGCGAG. Multiplying the six individual
allele frequencies would predict proportions of 11.30% and 0.0078%.
The observed proportions are 33.75% and 0.58%. Linkage and differences
between populations both affect pooled frequencies. Among the 1,006
European reference copies, the two patterns occur 265 and 16 times.
All six reference individuals heterozygous at each of the six positions
carry one copy of each pattern in the reference phase. The [Bray chip
check](outputs/bray.tsv) separately found seven of 461 complete comparison
people heterozygous at all six markers, after excluding the two focal
people and B0324. Neither count estimates the probability of discovery.

The [flank comparison](outputs/extension.tsv) matches the nearest 1, 3,
5 and 10 sites on each side where exactly one modern participant carries
both alleles. At ten positions to the right, the selected continuation
occurs with either six-site string in the reference panel, in 3 of 29
and 139 of 1,690 copies. Extending the match to the entire 52-marker
modern genotype overlap leaves zero reference copies of the selected
modern sequence and 60 of the alternative. One of those 60 also carries
the selected ten right-hand bases. The rarer string has little reference
coverage. Absence of its full extension from the panel cannot establish
a switch. The reference is phased statistically too.

If six errors were placed uniformly among the 14 opportunities specific
to Tell Masaikh, 9 of 3,003 possible sets would occupy six consecutive
positions anywhere. Restricting to three sites on each marker grid gives
1 of 840 sets. The [enumeration](outputs/exchangeable.tsv) also gives
the 35-site comparison and the counts for either end. These calculations
are conditional on an exchangeability assumption that the local structure
gives little reason to accept. They do not give the probability of a
phase error or of biological sharing.

## Read and imputation experiment

The [input ledger](outputs/inputs.tsv) includes the hash of the normalized
[NCBI SRA archive](https://www.ncbi.nlm.nih.gov/sra/ERR9856820), reference
files, executables and frozen study inputs. We verified 360,978,694 bytes,
MD5 and SHA-256 against the original acquisition record. We reconstructed
only chromosome 6 from 99,000,000 to 103,600,000, checked GRCh37 chromosome
lengths and sorted the records. The previous whole-run audit reported
0.4917-fold coverage on chromosome 22, mean read length 48.4 bases, and
terminal C to T and G to A fractions of 0.80% and 13.49% at the respective
first bases. These estimates are from that audit, separate from the
missing damage assessment in the public annotation. We verified the
stored hapROH allele order and GLIMPSE2 calls against the earlier
historical panel and its 2M observations.

For read counting, we removed duplicate, supplementary, secondary and
unmapped records and required mapping and base quality of at least 30.
We excluded two or seven terminal bases at both ends. We selected the
[54 linked markers](outputs/tags.tsv) on the reference panel before
counting the reads. Each allele used to distinguish the two strings
occurs on at least 95% of copies of one string and at most 5% of the
other. On the stricter filter, 19 of the 22 supporting fragments come
from 16 positions outside the earlier marker table. The [read totals](outputs/support.tsv)
give separate counts by base and read name. No read carried opposing
votes in the same comparison. The six focal sites and the linked sites
are reported separately.

[Excluding a reference superpopulation](outputs/tag_checks.tsv) left
21–24 supporting observations and zero opposite observations in every
eligible comparison. Excluding Europeans left 13 TGCGAG copies, below
the 20-copy minimum. Elsewhere in the overlapping target region, 117
strict observations at imputed heterozygotes gave 60 reference and
57 alternate bases. [This comparison](outputs/balance.tsv) checks for
gross imbalance across markers. It cannot exclude local mapping bias.

### How easily could a second pattern go unseen?

At all 18 linked positions with strict observations, every TGCGAG
reference copy has the allele opposite to the observed base. If a
chromosome carrying those same alleles provided half the observable
fragments and draws were independent, missing it in 22 draws would
have probability 0.000000238. At an observable share of 10% the
probability rises to 0.0985. With one draw per covered transversion,
the equal-share example gives 0.03125 from five sites. The
[sampling calculation](outputs/read_sampling.tsv) uses the probability
of missing the allele on a draw raised to the number of draws. It tests
a specified second chromosome and sampling scheme. Linkage in a different
population, preservation, mixture and allele-dependent read recovery can
all change those assumptions. These numbers are neither sample mixture
estimates nor probabilities of the competing histories.

### Which observations drive imputation?

The original GLIMPSE2 reference chunk 34 covers 99,755,641–102,637,937
with buffers to 99,148,073–103,485,598. The six disagreements lie
inside the same chunk. A mismatch at the seam between two imputation
chunks cannot directly account for their positions. We ran the frozen
AVX-512 executable with one thread per target and up to four simultaneous
jobs. The baseline uses two terminal bases masked and default mapping
and base quality cutoffs of 10. It reproduced all six high-confidence
genotypes and 510 other high-confidence homozygotes. The stricter
conditions use cutoffs of 30. The two masking treatments lower qualities
to 2 at every aligned position in the specified set. All [genotype
probabilities](outputs/imputation.tsv) are in the original orientation,
with the historical and modern patterns explicitly identified.
The [comparison counts](outputs/imputation_checks.tsv) record threshold
loss and genotype change separately. Reference-dependent genotype errors
can persist across seeds and masks, particularly at low coverage.
[Benchmarks of ancient genome imputation](https://www.nature.com/articles/s41467-023-39202-0)
provide context for this limitation.

## Reproduction

Use the compute host with the original comparison and public reference
files staged. Run `bash run.sh` from this directory. The original public
archive, cluster map, tool hashes and earlier checkpoints must match the
recorded inputs. The observed retrieval and extraction took 18 seconds,
and the 11 GLIMPSE2 tasks together took 13 seconds. The [durable
checkpoints](outputs/checkpoints.tsv) retain reference, alternate and
other read counts at 76,928 positions and dosage and genotype probabilities
at 796 positions for all 11 runs. Only this study's temporary download,
alignment slices and intermediate variant files are released after
verification. The original inputs remain unchanged.

Run `python3 -B verify.py` from this directory to check the compact files
with the standard library. `python3 -B figure.py` regenerates the figure
using Matplotlib.
