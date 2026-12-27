# Does one copy connect Tell Masaikh to a longer medieval Jewish match?

The three intervals, older marker comparisons and discrepant endpoints
are known before this analysis. This is a targeted follow-up. Use only
the three public people and public comparison chromosomes. Let T denote
ROQ4 from Tàrrega, E denote I13865.AG from Erfurt, and R denote R3359.SG
from Tell Masaikh. The previous [read comparison](../chr6_boundary/README.md)
tested a modern reference near the first six disagreements. This test
asks which historical copies could be shared and whether a later common
ancestor of T and E can be distinguished. It cannot establish a family
relationship, religious identity, migration, or an ancestral homeland.

## Competing explanations

1. All three share one ancestral copy over a shorter interval. T and E
   inherited that copy in a longer stretch through a more recent common
   ancestor. A crossover anywhere on the path to R can shorten both
   of R's matches relative to the medieval match.
2. All three inherited the same local copy through branches separating
   at about the same time. Random transmission can leave different
   lengths. Separate histories within the medieval pair need not follow
   from their longer match.
3. The matches use different copies. Examples include T matching E on
   one copy and R on the other, or three distinct pairwise matches with
   no copy shared by all three. Background similarity, errors in genotype
   estimation, inferred phase switches and uncertain ends can mimic
   parts of these patterns.

## Fixed regions and direct evidence

* Reproduce the earlier chromosome 6 ancIBD calls with the stored
  diploid files and survey settings. Use one genetic map. Verify build,
  allele order, sample identities, dates, quality flags and hashes.
  Retain the reported 91,646,159–106,805,167 T–E interval and the
  alternative 92,432,608–103,229,346 interval. The latter truncates
  the three-way intersection. Neither is a new independent observation.
* At each jointly called T–E marker with genotype probability at least
  0.99, record a required shared base if either person is homozygous
  and both allow that base. Keep conflicts, heterozygous ambiguity and
  missingness visible. Repeat at 0.999. Test R against this reconstruction
  across the full span, the R–T interval (100,289,626–106,369,045),
  the R–E interval (102,609,098–106,350,725), their intersections with
  both T–E estimates and the adjacent portions. Count separately the
  two marker grids and transversions. Inspect original reads at conflicts
  within the available archive. Count where R and E require opposite
  alleles from T. Distinguish a sitewise requirement from continuous phase.
* Inspect the original ancIBD five-state outputs for each pair. At each
  position compare the preferred copy in the same person across both
  pair comparisons. Use posterior sharing at least 0.99 for all three
  and conditional copy preference at least 0.90 for each of the two
  comparisons per person. Report agreement and opposition, including
  the number of positions resolving all three people, their distribution,
  and transversions. Repeat at 0.75 and 0.95. A simultaneous relabeling
  of one person's two copies must preserve the comparisons. Check phase
  sensitivity with the toolkit's three-person review using each person's
  phased genotypes with the other two original allele observations.
  No multiplication of dependent pair probabilities.
* Independently of inferred copy labels, run the toolkit's local copy
  assignments on one observed allele per person per site. Compare one
  common copy against all other assignments, including a different
  shared copy on every pair, separately for transversions and transitions.
  Use the archived counts, the larger Tàrrega file alone, seven and two
  terminal bases removed, European and full 1000 Genomes frequencies,
  repeated random allele draws and quarter omissions. Contrast the longer
  and shorter intersections and the portion where the two Syrian matches
  disagree. Include markers outside the imputation grid. Inspect combined
  scores only on identical sites within each comparison. Marker scores
  are descriptive and sites are linked.

## Controls and decision

Use phased European comparison chromosomes sampled from distinct people
to construct known common copies, the two links on opposite copies in
T, the three-way cycle of pair matches, T–E alone and independent copies.
Keep the same marker positions and observed coverage. Vary the frequency
of inferred switches and include a clean control. Use at least 100 trials
per main scenario. Contrast observed and simulated allele assignments
with the same toolkit. Run the actual ancIBD caller on planted T–E and
R–T spans in the same region. In a completely nested insertion R–E
has the R–T span. Record failed recoveries, displacement of endpoints,
and agreement of local copy assignments. Stress controls with imperfect
calls. These are conditional tests using reference chromosomes, not a
simulation of the original sequencing and imputation workflow.

Require at least 20 fully resolved positions spanning both halves and
at least five transversions for a comparison of all three inferred
copies. Call an inferred copy pattern concordant if at least 95% of
these positions agree, with no sustained opposite pattern in a half.
For the read comparison require positive common-copy advantage for both
marker types in the median draw, both frequency panels and trims, with
the direction retained under quarter omissions in the main comparison.
Require at least 20 covered transversions and five per half. Before
using either rule to discriminate, require recovery of at least 80% of
its corresponding positive controls and at most 5% positives for each
applicable alternative under comparable conditions. Report power lost
to discovery separately. A simulated effect, a failed filter or a single
orientation alone cannot establish descent. Report conflicts and limits
even if any one control passes. Do not change a network or a kinship score.

## Timing and endpoints

Use the crossover simulation from the [dating analysis](../chr6_dating/lengths.py)
on each branch of a three-leaf tree. Draw the shared branch once. The
two pair extents on each side of a shared locus are limited by the
first crossover along their respective paths. Two of the three ends
on each side must therefore coincide for ideal uninterrupted sharing.
Compare the observed discrepancies with the planted controls. Compare
the dates already tested for the older ancestor with a simultaneous
split and a later T–E split, including 900, 1050 and 1200 CE. Report
sensitivity to the 4 and 5 centimorgan discovery thresholds, sampling
an interval versus a fixed locus, dates, generation length and the
alternate endpoint. Condition explicitly on a shared position and on
the weaker 3 centimorgan follow-up for the third person. Compare
frequencies of the long medieval span and the shorter intersection,
including a test within half a centimorgan of the observed R–T length.
Report exact and perturbed geometric constraints separately. No dating
claim if a common copy is unresolved or observations cannot distinguish
the scenarios. The original sampling across people and regions does
not supply a prior distribution over histories.
