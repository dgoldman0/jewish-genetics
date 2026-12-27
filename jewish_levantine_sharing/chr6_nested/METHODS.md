# Methods for the historical chromosome 6 comparison

The [initial design](DESIGN.md) preceded scoring. Earlier work had
already identified the three people, both medieval intervals and the
six disagreements. Later checks followed inspection of the [first
42 markers](EXPLORATORY.md), [reporting thresholds](ENDPOINTS.md),
[gap between the two calls](GAP.md) and [genotype probabilities](CONFIDENCE.md).
These checks describe one selected region. They do not replicate the
discovery independently.

## Sources and marker identities

[Sample records](outputs/samples.tsv) give dates, assay types, release
status, contamination measures where available and warnings from the
[read study](../chr6_boundary/METHODS.md). T, E and R denote Tàrrega
ROQ4, Erfurt I13865.AG and Tell Masaikh R3359.SG respectively. The data
use GRCh37, one-based inclusive coordinates and the original genetic map.
E has a damage warning and the lowest genome-wide proportion of genotypes
with probability at least 0.99 among the three. The record for R lacks
damage and mitochondrial estimates. The X chromosome quality field for
T remains unknown. No sample was excluded. Separate transversion counts
check sensitivity to damage affecting transitions.

[prepare_trio.py](prepare_trio.py) verifies the archived chromosome
files, reads, panel and tool identities against the boundary study's
ledger. It compares the positions, bases and genetic map at all
75,864 chromosome 6 markers, checks allele orientation against the
earlier 2M marker set and uses the survey's allele frequencies. The
historical genotype probabilities and estimated copy labels come from
the previous imputation. At genotype probability 0.99 or higher, the
estimated dosage agrees with the most probable genotype. The local
alignment checks all 10,947 imputation positions from 85 to 114 million
bases and 3,424 positions covered directly in all three people with
two bases trimmed. The union contains 13,789 unique positions on the
1000 Genomes Project Phase 3 biallelic panel.

The [input ledger](outputs/inputs.tsv) includes the compute host's
[source hashes](outputs/sources.tsv). The identities of the three raw
sequence files come from the earlier acquisition ledger. We rechecked
the derived allele archives and their metadata. The current run did
not download raw reads or repeat imputation. The [result manifest](outputs/checksums.tsv)
covers compact tables and the figure.

## Genotype constraints and estimated copies

[trio_data.py](trio_data.py) fixes the pair order and the bounds from
the [carrier study](../chr6_carriers/outputs/spans.tsv). In the
[sequence table](outputs/sequence.tsv) a dose is the number of
alternate alleles, gp is the largest genotype probability, grid marks
the 2M intersection and tv marks a transversion. TE and TER give the
base required by a shared chromosome in the two or three people.
Suffixes 990 and 999 require 0.99 and 0.999 respectively. A dot denotes
a missing or ambiguous base. An exclamation mark means that R excludes
the TE base. Opposite medieval homozygotes would exclude any TE base.
Neither cutoff retains one. The [regional counts](outputs/reconstruction.tsv)
distinguish a fully called marker from one at which TE fixes a base.
The regions overlap. The first 42 sites and the gap are disjoint.

[posteriors.py](posteriors.py) calls the original ancIBD program with
the survey's 3 cM follow-up minimum and 0.99 sharing cutoff. Each
pair reproduces the [archived coordinates](outputs/segments.tsv).
For each marker the program supplies one probability of no sharing
and four probabilities indexed by the two possible copy labels in each
person. The shared states are ordered 00, 01, 10, 11 in file order.
We sum over a partner's labels and divide by total sharing probability.
[The resulting columns](outputs/margins.tsv) give the probability of
copy 1 conditional on sharing. Relabeling both copies of T everywhere
in the input permutes the expected states, preserving the endpoints
and the probabilities to within 5 × 10⁻¹³.

At a marker we require at least 0.99 sharing in all three comparisons
and a preference of at least 0.90 for one copy in both comparisons of
each person. A local probability passing 0.99 need not form a reportable
3 cM segment. [Runs](outputs/runs.tsv) name the people whose preferred
copies differ. The overall rule requires 20 resolved sites, five
transversions, at least one site per genetic half, a majority agreeing
in each half and at least 95% agreement overall. The common region
gives 659 of 737 agreements at copy preference 0.75 and 552 of 552 at
0.95. Both cutoffs change the sites tested. Positions are linked and
the three comparisons reuse genotypes. We do not multiply probabilities
or treat site counts as independent trials. The [first block check](outputs/masked.tsv)
removes sites only at the ancIBD stage.

[phase.py](phase.py) also uses the Genetic Kinship toolkit's Study 40
challenge configuration for one phased person and two original
single-allele observations. It rotates the phased role among all three
people and uses European and global allele counts. [These results](outputs/phase_review.tsv)
compare assignments under the toolkit's assumptions. All six tests
in the short alternative intersection lack adequate markers.

## Observed bases

[read_review.py](read_review.py) uses seven-base and two-base end trims
of the original allele counts, with mapping and base quality at least
30. It retains the larger Tàrrega run alone because observations in the
smaller run overlap it. The public runs are ERR16914979, ERR9837046
and ERR9856820 for T, E and R. The [earlier read preparation](../chr6_boundary/METHODS.md)
describes the acquisition, filtering and comparison of the two Tàrrega
runs. The observed bases avoid using the estimated copy labels.
They can also have contributed to the imputation.

At each site covered in all three, sample one base per person from
that person's counts. Repeat 21 times, pairing the random draws across
frequency references. Use 1,006 European chromosomes or all 5,008
chromosomes, requiring at least two copies of both alleles. The
toolkit's `copies.compare` compares the shared copy with the strongest
of eight alternatives. It sums log likelihoods within each class
of markers. The [difference](outputs/read_checks.tsv) is positive
when a common copy leads. The alternative can change between draws.
Omission zero includes the whole interval. Omissions one through four
remove each successive quarter of genetic distance. Separate checks
restrict to markers outside the imputation set or exclude the six
sites and 54 linked markers.

Both transitions and transversions must favor sharing in the median
draw under each trim and reference. The seven-base European comparison
must retain that direction under all four omissions. Require 20
transversions and at least five per half under each comparison.
[Summary decisions](outputs/read_decisions.tsv) include insufficient
coverage. The [right piece](outputs/right_checks.tsv) uses the same
procedure. The [gap counts](outputs/gap_reads.tsv) instead allow
positions covered only in T and E, with one or three unanimous
observations each. Only two such positions reach depth three in both
people at the seven-base trim.

## Reporting and simulation controls

[endpoints.py](endpoints.py) reuses ancIBD's block reporting with
the [26 settings](outputs/intersections.tsv) specified in the
follow-up. At the original 0.99 sharing threshold the default maximum
gap is 0.75 cM. With merging disabled, the first medieval call ends
at 103,229,346 and the second starts at 103,486,590. A 4 cM minimum
also removes both the shorter call and the Erfurt–Tell Masaikh call.
The exploratory network's medieval interval starts at 92,432,608,
so its left boundary differs from the first unmerged call even though
the right boundaries coincide.

[gap.py](gap.py) reruns the original caller after [local omissions](outputs/gap_omissions.tsv).
The nearest confident [assignments on the two sides](outputs/flanks.tsv)
do not establish phase across the gap. At preference 0.90 the first
clear assignment on the right lies at 104,214,242, well beyond the
start of the second block. [confidence.py](confidence.py) applies
each minimum genotype probability across the chromosome to TE or TER
before calling all three pairs again. This changes marker density
and removes both errors and potentially informative observations.
For the opening 42 markers it also reports each person's assignment
from the two relevant comparisons alone.

[controls.py](controls.py) samples one chromosome each from six distinct
European donors in the same region. Trial seeds 64217–64336 repeat
across scenarios, so comparisons are paired. Subsetting to 85–114
million bases reproduced the three original calls and the 586 copy
agreements. The [2,160 trials](outputs/trials.tsv) include six
configurations. In each insertion TE shares copy zero throughout the
medieval span except in the independent control.

| Model | Additional inserted matches |
|---|---|
| common | R0 matches T0 throughout TR. ER therefore equals TR. |
| switch | R0 matches T0 inside ER and T1 in the rest of TR. |
| opposite | R0 matches T1 throughout TR. |
| cycle | R0 matches T1 throughout TR and R1 matches E1 within ER. No copy occurs in all three. |
| TE | Only T and E have an inserted match. |
| none | Six original donor copies with no insertion. |

Clean inputs have exact genotypes. The phase condition exchanges copy
labels separately per person at a mean of 0.5 events per cM. The stress
condition also flips a random allele with probability one minus the
historical maximum genotype probability and assigns that maximum
to the resulting dosage, dividing the residual equally. This is a
stress test. It cannot reproduce correlated errors in imputation.
All trials use ancIBD itself. The [recovery table](outputs/recovery.tsv)
separates all trials from those recovering three calls at the midpoint
of ER with TR at least 5 cM. The original left discrepancy of 2.035 cM
or more occurs in zero of 120 clean common insertions, 46 switch
insertions and 42 cycles. Other parts of the genome-wide nomination
process are outside the simulation.

The [720 direct observation trials](outputs/read_trials.tsv) use
seeds 84001–84120, the same six configurations, historical depths and
a 0.5% symmetric base error. Counts at the second trim add observations
to the first. The full test of a common copy uses the original ER
intersection. The [join trials](outputs/join_trials.tsv) compare an
uninterrupted TE match with T1 matching E0 on the left and T0 matching
E1 on the right, leaving the intervening sites as originally sampled.
R0 matches T0 throughout TR in both cases. We ask whether 100 and 105
million bases occur in a single reported interval and whether two
qualifying intervals were present before merging. The depth of the
dip refers to the minimum sharing probability between those points
or in the observed gap. [Mask controls](outputs/mask_trials.tsv) repeat
the clean and stress conditions using the historical TER marker masks.
The aligned column counts recovered survey examples with left endpoints
of TR and ER within 0.05 cM. The masks reproduce lost positions without
reproducing the dependence of genotype confidence on the genotype.

## What can the lengths tell us?

[lengths_joint.py](lengths_joint.py) extends the [earlier exponential
crossover model](../chr6_dating/lengths.py) to a single shared position.
Let x be the year of the older ancestor and y the year of the medieval
pair's common ancestor, with y equal to x under a simultaneous split.
Let e and s be the Erfurt and Syrian sample dates and g the years per
generation. The three arms from the common junction, in generations,
are (1348 − y) / g, (e − y) / g and (s + y − 2x) / g. The last arm
includes both sides of the older split. Negative year numbers follow
astronomical numbering, so −999 means 1000 BCE.

Assume independent Poisson crossovers on the three arms, with rates
per cM equal to their generation counts divided by 100. Draw the TR
length conditional on passing 4 or 5 cM. For a selected tract, use
an exponential excess over the cutoff. For a prespecified locus, use
a gamma distribution of shape two conditional on passing that cutoff.
Place the shared position uniformly within TR. On each side, assign
the limiting crossover to T or R in proportion to its rate. Extend
the other arm by one independent exponential distance. Draw the E
distance independently. Each pair ends at the nearer of its two arms.
Each arm is drawn once per side. This retains dependence among the
three lengths.

The two closest ends on either side must coincide because the first
crossover limits two pairs. [The observed left discrepancy](outputs/geometry.tsv)
requires a minimum movement of about 1.018 cM at one end even if both can move
equally. If TE contains TR, the ER and TR extents must coincide on each
side. Their observed lengths differ by 2.105 cM, so a tolerance of
0.5 cM each cannot satisfy both lengths and containment. This identity
applies to one uninterrupted history with exact endpoints. Recombination
onto another matching background, different copies and errors in the
estimated endpoints all lie outside that model.

The [28 million draws](outputs/timing.tsv) cover 240 combinations.
The baseline uses 741 CE for R, 1300 CE for E, 28 years per generation,
a 5 cM threshold and tract sampling. The selected column requires
both other lengths at least 3 cM and TR within 0.5 cM of 5.993 cM.
The long columns count TE lengths at least as large as the original
or alternative call among those selected. The all-length columns
also require ER and TE each within 0.5 cM of their respective targets.
The containment columns further require TE to cover TR. These are
conditional simulations given a shared position, with no model of how
often the three people share such a position. No frequency is a
probability of a historical date or of the proposed family history.

## Reproduction

Use the parent study's public inputs, the archived read counts, the
survey's ancIBD environment and Genetic Network Discovery revision
`f52336dbb1191c93cae9d7acfa62d5f33b835cd1`. The
[ledger](outputs/inputs.tsv) lists the specific program and input
hashes. The analysis uses the toolkit's source checkout and the existing
study environment. From this directory on the compute host run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for program in prepare_trio posteriors phase controls read_review lengths_joint endpoints gap joins confidence mask_controls
do
    nice -n 15 ../../.venv_study3/bin/python -B "$program.py" || exit 1
done
```

Retrieve the compact tables. On the analysis checkout, run
`python3 -B figure.py` with Matplotlib, then `python3 -B finish.py`
to regenerate the manifests. To verify an existing checkout directly,
run `python3 -B verify.py` with the standard library. It checks hashes,
reconstructs the marker calls and copy comparisons from the saved
tables, reconciles the trial totals and checks the timing constraints.
External raw files and the compute environment remain identified by
their recorded hashes. The local verifier does not rerun ancIBD.
