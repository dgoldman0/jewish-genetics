# What the chromosome 6 searches tested

The primary question was whether another dated person could narrow
the [earlier estimate](../chr6_dating/README.md) for R3359.SG and ROQ4.
The second question was whether segments involving other people can
represent the same chromosome copy. The [design](DESIGN.md) at
`f093249` preceded scoring. The [follow-up checks](FOLLOWUP.md) at
`de5a07f` and `54b579a` record which results motivated additional
comparisons. They reuse selected markers and cannot independently
confirm a discovery.

## Finding historical candidates

We used the public 41-panel collection from Study 64 of the cross-site
kinship project and the experimental scanner from the Genetic Network
Discovery toolkit at `34c6adaa`. The collection has one primary
genetic identifier per individual. We checked unique master identifiers
and excluded the defining genetic identifiers. The [source register](outputs/inputs.tsv)
records SHA-256 hashes, including the public series, the
[Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW)
(AADR) v66.p1 map and annotation, and the earlier estimates of the modern
chromosome copies. Coordinates are GRCh37 throughout.

The defining historical genotypes came from aligned diploid genotype
probabilities for R3359.SG and ROQ4. We required at least 99% probability
and a homozygote in at least one person with no opposing homozygote.
Of 1,553 bases fixed by the historical pair in the primary interval,
1,111 aligned to the historical collection. They include all 1,096
on the prior study grid and [15 additional transversions](outputs/extra_markers.tsv)
on the larger collection map. Every aligned base agreed with the prior
reconstruction. Restricting the interval to the prior grid left
[the first three ranks unchanged](outputs/restricted_top.tsv).
The [observed-allele counts](outputs/observations.tsv) also compare
the 160 bases fixed by the original four people on their earlier
marker grid and the 970 historical markers outside those 160.
Only 141 of the 160 are fixed by the historical pair alone. A
single observed allele can come from either copy, so an observed
difference does not exclude a carrier.

The [cohort record](outputs/cohort.tsv) identifies two disjoint
frequency sets. The eastern set uses 384 people from the Middle East,
Roman Anatolia and two Mediterranean panels. The western set uses
1,062 from Roman Italy, Iberia, the Balkans, Bronze Age Aegean and
Anatolian groups, and the Punic and Greek Mediterranean panel. We
assigned overlapping memberships to the first set and excluded
connected and reserved profiles, people flagged for transversions
only, the defining people and the four controls. Frequency samples
can themselves appear among targets. These are sensitivity comparisons
of the same targets.

The scanner retained sites with at least ten frequency observations
and allele frequency 5–95%. It compared one observed allele per target
against 635 or 633 primary sites, depending on the reference set.
Heterozygote codes were disallowed. The alternate sets of 250,000-base
blocks each needed at least 25 called markers, five transversions, an
all-marker standardized agreement score of at least 2.5 and a positive
transversion score. The separate full-marker ranking requires 50 calls
and ten transversions in total. This explains why more people qualified
for ranking than for the split test. Linked markers, population structure
and selection across many people preclude reading scores as calibrated
probabilities of inheritance.

The [full results](outputs/hits.tsv) preserve the additional tests.
For an interval of at least four centimorgans, the mismatch rate with
each historical person must be below 65% of background on both marker
classes. At least 75% of qualifying subintervals must have low mismatch.
The toolkit's two-state hidden Markov model must support a minimum
all-marker span of four centimorgans or 70% of the interval, whichever
is larger. On transversions it requires 2.5 centimorgans or 40% of
the interval, whichever is larger, and log likelihood gain above one.
A zero model span can also indicate that the mismatch requirement
prevented a fit. The restricted Erfurt interval is too short to
pass by construction.

We retained all dates. The scanner uses the collection mean of
741 CE for R3359 and the historical convention of 1190 CE for the
Norwich control. For a candidate to predate R3359 we checked the end
of the reported range against 680 CE. [Sample reviews](outputs/quality.tsv)
include the assay, family flags, archive assessment, damage and
available contamination estimates. A dot or two dots denote missing
information. Of 184 profiles in the review table, 24 have only the
collection metadata. This includes four of the 33 primary candidates.
The eight candidates that passed both the primary and trimmed tests
with both reference groups all have AADR records. The [historical anchor records](outputs/anchors.tsv)
retain the parent study's warnings and exclusions. A screening score
cannot overcome a missing quality check.

### Recovery tests

The positive comparison uses SB676.SG from Norwich and ROQ2 from
Tàrrega on chromosome 4. I14903.AG from Erfurt ranked first under
both frequency sets. I13865.AG was a partial comparator on chromosome
6. Neither control qualified under the complete continuity requirement.
[The control table](outputs/controls.tsv) includes unsuccessful checks.

We sampled 32 western profiles per band with seed 294704. The bands
cover 50–199, 200–499 and at least 500 calls. They count
observations among all 1,111 fixed positions before frequency filtering.
The [288 calibration profiles](outputs/trials.tsv) preserve actual
missingness, the eastern frequencies and observed flanks. For each
profile the original sequence served as a control. For a full insertion
we selected the template allele with probability one half at each
observed fixed marker, leaving the background allele otherwise. A
second insertion used the same draws up to the physical midpoint only.
All other markers remained unchanged. This models random observation
of one of two alleles at those positions. It does not simulate complete
diploid inheritance at unobserved or unresolved sites. The simulations
cannot give a population-wide false-negative rate.

## Positional and direct genotype checks

We used the packaged `genetic_network.loci.report` with the same
region and screen arguments as `genetic-network-loci`. We queried the
merged release, the exploratory Jewish panel and the modern Levant
panel separately, each with its own pedigree evidence and a four
centimorgan minimum. The merged query included three
[previous survey comparisons](../../historical_network/22_levant_medieval_jewish_geva/outputs/stage1_cluster_carriers.tsv)
as a separate source. The [inventory](outputs/intervals.tsv) keeps
intervals below the cutoff and marks eligibility with and without
requiring distinct family groups. We used physical positions for
intersections. The scanner's 5.987 centimorgans for the primary
interval and the phase review's 5.951 come from different maps.

We recovered the two additional modern pairs from the
[earlier entries](../outputs/entries.tsv), checked the original array
calls against both frozen phasing inputs, and compared 688 markers on
chromosome 6 across the 467 individuals against the parent cache.
Alleles are aligned by position and ordered bases. Historical calls
require both a valid genotype and the stated probability threshold.
The [compatibility table](outputs/compatibility.tsv) separates the
original grid, sites outside that grid and array sites on the earlier
map without a corresponding historical genotype. The withheld count
uses only the second category. For each group the joint test checks
all genotypes complete at that site. The fixed-base test checks only
sites where the specified template already requires an allele. A
conflict in one member can disappear from a joint test when a second
member lacks a call. The [positions](outputs/exclusions.tsv) and
[longest gaps between exclusions](outputs/bounds.tsv) bound possible
sharing under exact genotypes. Gaps can include untyped positions.

The [toolkit phase review](outputs/phase_review.tsv) uses the existing
Study 40 challenge settings. Each test takes one phased member of the
original modern pair, one or two unphased participants and a single
observed historical allele. It uses the earlier 1000 Genomes frequency
counts excluding the Utah sample of European ancestry, the historical
map and three frozen modern phasing runs. We tested each original
participant in the phased role. Historical and modern comparisons
share both observations and phase estimates. These event rankings have no independent six-person
calibration.

### Repeating the modern phasing

The original [Beagle 5.5](https://doi.org/10.1016/j.ajhg.2021.08.005)
runs separated B0418 and B0462, but the modern background included
B0047. We checked every background genotype against the public chip.
We then removed B0047 alone and repeated the analysis after removing
B0047, B0157, B0168, B0175, B0258, B0430 and B0458 together. We kept
the same map, 1,565 input markers including flanks, 150 simulated
pairs, seeds, original genotypes and the earlier Beagle wrapper
with imputation disabled. The [choice of copies](outputs/refit_choices.tsv)
used agreement at 200 original modern markers. We compared the chosen
copies at 776 withheld markers. The [simulated controls](outputs/refit_controls.tsv)
test the earlier requirements, including 95% accuracy for proposing
a base at sites where both people are heterozygotes. A change in the
background also changes the stochastic fit.

## Reproduction

1. Use `python -B inventory.py` from this directory with the public
   network catalog and toolkit beside the repository. Stage the scripts,
   both design files and the three local inventory tables on the compute
   host beside the parent public study and its reconstruction.
2. Run `bash run.sh` on the compute host with the public caches
   identified above. It uses one numerical thread, lowered scheduling
   priority and the existing study environment. Intermediate bundles,
   controls and refits remain under the ignored `work/` directory.
   With completed refits, `bash run.sh --verify-cached` rebuilds the
   exact phasing inputs and checks their hashes, the map and each
   output before reusing the phasing results.
3. Retrieve the compact output tables. Run `python -B sources.py` with
   the public `v66.p1_1240K.aadr.PUB.anno` file as its argument. Run
   `python -B figure.py` to draw the genotype comparison.
4. Run `python -B verify.py` to check the archived results using only
   the Python standard library and this repository. This checks hashes,
   counts and cross-table relationships. It cannot verify the raw DNA
   independently of the original public data preparation.

## Verification record

The first source comparison identified an earlier version of the
preparation script `diagnostics.py` on the compute host. Its checksum
matched commit `14cbbf6`. The only difference was an unused import.
After synchronizing the repository version, the replay rebuilt the
phasing inputs and verified all 12 cached pairs of input and output
hashes. The 45 result tables were byte-identical. The source register
now records the synchronized script. The chromosome 4 control counts
use the 1190 CE reference for both the scanner and the separate audit.
