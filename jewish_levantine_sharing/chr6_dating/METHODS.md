# Evidence and reproduction

## What was sampled?

The [sample review](../chr6_reconstruction/outputs/samples.tsv) records
the dates, sequencing assays, release checks and missing quality fields.
The Tell Masaikh and Tàrrega calls come from public whole-genome data
(PRJEB53564 and PRJEB107193). The release lacks mitochondrial and
damage estimates for R3359.SG and an X contamination estimate for ROQ4.
We retained the earlier 0.99 genotype probability threshold, checked
transversions separately and kept direct observations distinct from
imputed genotypes. I13865.AG from Erfurt (PRJEB53475, 1240k capture)
has a damage warning. The Erfurt overlap defines a shorter test, without
adding another person to the reconstruction or an independent length
to the date estimate. The two modern Bray profiles come from genotyping
arrays (GSE23636).

The original ancIBD call is shorter than 8 cM, the length above which
[Ringbauer and colleagues](https://doi.org/10.1038/s41588-023-01582-w)
reported robust detection under their tested coverage conditions.
The evidence here includes allele compatibility and prior read checks.
The length analysis assumes one inherited tract and takes the endpoints
as given in each scenario. It cannot validate that assumption. The
[earlier phase tests](../chr6_reconstruction/README.md) leave open
whether the four people share a continuous copy.

## Searching phased chromosomes

The [design](DESIGN.md) specifies the four nested [windows](outputs/windows.tsv)
on GRCh37. The primary window begins immediately after the disputed markers.
The actual crossover positions remain unknown. We reproduced the historical consensus used in
the [Levant survey](../../historical_network/22_levant_medieval_jewish_geva/stage2_geva_and_gamma_dating.py).
It admits a high-confidence homozygote in R3359 or two concordant
homozygotes among the historical samples, excluding opposed homozygotes.
The other two templates require calls from all members of the historical
pair or all four people. We checked their forced alleles with
`build_consensus_template` in the genetic-network-discovery toolkit.
No new phasing or segment calling was performed.

For 1000 Genomes Phase 3, we required the GRCh37 reference and alternate
alleles in order. For the [HGDP phased genomes](https://doi.org/10.1126/science.aay5012)
we required a reciprocal placement on GRCh38, complemented bases on
reverse alignments and allowed an exchange of reference and alternate
labels with the corresponding change of dosage. Ambiguous matches
were excluded. We counted a diploid conflict only when neither allele
matched. The phased test follows each reported chromosome separately.
A genotype had to contain two phased alleles to count for either test.

In [carriers.tsv](outputs/carriers.tsv), `prior` denotes the original
503 European or 237 HGDP participants within the larger panels. The
survey replication retains only polymorphic sites complete in the 237
for HGDP. In both original panels, every person had more than two
conflicts, as in the survey. The complete-panel filter would have retained just 42
of 244 primary sites for all 929 HGDP people. The [coverage clarification](DESIGN.md#hgdp-coverage-clarification-before-repeating-the-failed-check)
retains each person's observed genotypes and requires at least 90% of
specified sites in that person. All 929 qualified for the primary
comparison. The table gives total, aligned and complete sites, the
range of usable calls and the qualifying denominator. The transversion
subset is marked `tv=1`. One chromosome came within one difference on
the small Erfurt transversion subset (29 sites in 1000 Genomes). Its
full-marker comparison had at least 17 differences.

All [64 positive controls](outputs/planted.tsv) recovered the source
chromosome and all failed after two incompatible homozygotes were
introduced. These are checks on the counting code. They do not test
statistical phasing accuracy. The [carrier requirement](outputs/branch_gate.tsv)
failed before mutation specificity could be assessed. There are
[no eligible long-copy matches](outputs/followup.tsv).

## GEVA in a separate panel

The second experiment uses the mutation age method of
[Albers and McVean](https://doi.org/10.1371/journal.pbio.3000586).
We used 50 modern people each from the Toscani, Iberian, Utah European
ancestry and British samples of 1000 Genomes. None of the four people
in the reconstruction entered the GEVA panel. The scan used 55,831
segregating markers including 2 Mb of flanking sequence on either side.
[Selection](outputs/selected.tsv) required the proposed base to be
the derived alternate allele, with a 1000 Genomes ancestral annotation
equal to the reference and 4–39 copies among 400. No
transversion or site with two matching direct observations qualified.
The HGDP chimpanzee and Ensembl ancestral annotations also give C for
rs1415483. The historical observations would allow C on the other copy.

We used the survey's seeded GEVA binary with the chromosome 6 genetic
map, 28 years per generation and a mutation rate of 1.25 × 10⁻⁸ per base
per generation. The [clock estimates](outputs/ages.tsv) include mutation
(M), recombination (R) and joint (J) medians with and without filtering.
For effective sizes of 5,000 to 20,000, filtered joint medians range
from about 105,100 to 125,400 years. At 10,000 the unfiltered mutation
and recombination medians differ markedly (68,352 and 4,299 years).
The number of discordant pairs is capped at 10,000 before filtering.
This sensitivity argues against assigning a precise age even to this
single variant.

All [four repeated runs](outputs/repeats.tsv) at 10,000 reproduced the
same site and pair files. The three [known-age simulations](outputs/controls.tsv)
reproduced all 18 archived clock and filter results. Filtered joint
medians were 1.16, 0.66 and 0.53 times the true ages of approximately
47, 150 and 500 generations. All three fell within a factor of two. The
real marker's filtered estimate is far beyond these simulated ages.

## Dating a selected tract

Let the sample dates be s and t, the common ancestor's date y, and
the generation length g in years. The two paths together span
G = (s + t − 2y)/g meioses. With independent Poisson crossovers the
rate per centimorgan is r = G/100. We use an
[exponential length distribution](https://pmc.ncbi.nlm.nih.gov/articles/PMC3630807/)
for a segment found by scanning. A [specified position](https://pmc.ncbi.nlm.nih.gov/articles/PMC6848988/)
instead samples longer segments more often. Distances to the two
ends sum to a shape-two Gamma variate. This second case connects
the calculation to the [Gamma method](https://pmc.ncbi.nlm.nih.gov/articles/PMC4125402/)
and the earlier survey's conditional likelihood. No founder mutation
was established to specify a position before the original scan.

For observed length L and minimum k, the two conditional densities
for L ≥ k are

- Tract sampled in a scan — r exp[−r(L − k)].
- Segment through a specified position — r² L exp[−r(L − k)] / (1 + rk).

We maximize each density subject to y ≤ s. For the 95% sets we invert
the conditional survival probability S(L)/S(k) between 0.025 and 0.975,
using S(x) = exp(−rx) or (1 + rx) exp(−rx), then intersect with the
allowed dates. Astronomical year 0 in the tables means 1 BCE. For
the measured length at 741 and 1348 CE with 28 years per generation,
the tract model gives about 1548 BCE to 741 CE for the 4 cM threshold
and 4157 BCE to 741 CE for 5 cM. The upper limits here come from the
older sample. These are conditional model results, with no correction
for background demography, marker selection, calling errors or later
ascertainment in modern arrays.

The [replay](outputs/replay.tsv) preserves the survey's 595 and 659 CE
estimates. Those used both historical comparisons without adjusting for
the length cutoff.
The 4 cM truncation includes only ROQ4. The survey routine rounds G to
one decimal before converting to a year, yielding 146 CE at the Tàrrega
date versus 145 CE with full precision. Its unconditioned estimate of
811 CE for that pair exceeds the Syrian sample date used in the model
and is retained only for the audit.

The [sensitivity grid](outputs/lengths.tsv) includes three Syrian dates,
three generation lengths, two sampling assumptions, three cutoffs and
five lengths. Prefix tests subtract the map distance removed from the
reported 5.993 cM. At a 5 cM cutoff, changing the assumed length by
−0.5 or +0.5 cM moves the tract peak to 1796 BCE or 107 CE respectively.
The [simulation](outputs/calibration.tsv) sums independent exponential
lengths for the locus case. At each test date we simulate one million
tracts and reuse them across cutoffs. Conditional coverage of the
nominal 95% sets ranged from 94.8% to 96.1%. This checks the mathematics
under the stated assumptions. It gives no empirical calibration for
ancIBD endpoints or for the probability of shared descent.

## Reproduction

Run `python3 -B verify.py` here for an offline check of the persisted
tables, prior study inputs, eligibility decisions, control results,
likelihoods, confidence sets and simulations. Run `python3 -B figure.py`
with Matplotlib and NumPy to rebuild the figure.

For a full run, stage the [reconstruction](../chr6_reconstruction/README.md),
the [disagreement checks](../chr6_disagreements/README.md) and the
[Levant survey](../../historical_network/22_levant_medieval_jewish_geva/README.md)
in the public project. Retain the reconstruction's chromosome 6 archive,
the survey's public reference files, the seeded GEVA installation
and msprime environment from the [earlier dating study](../../jewish_founder_populations/07_dating_shared_copies/METHODS.md).
The [input register](outputs/inputs.tsv), [software versions](outputs/versions.tsv)
and [GEVA input hashes](outputs/geva_inputs.tsv) identify the exact
resources. Run `./run.sh` on the compute host. It retrieves the HGDP
slice and 1000 Genomes annotation range when absent, runs the tests
and verifies the saved checksums. A second run with these inputs
cached took 73 seconds on GEEKOM and reproduced all 18 tables.
The scripts keep genotype and GEVA intermediates in the ignored work directory.
