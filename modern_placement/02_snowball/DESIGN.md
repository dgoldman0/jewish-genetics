# Can a shared stretch lead us to another carrier?

## Registration and scope

This first two-round search starts with published public samples and earlier results at revision
`8a0bb71ae353137d8ecb811ca54662bbca65e37a`. Those results, the chronology and
the published maternal summaries are already known. This registration precedes the new
genotype scoring. It treats a chromosome interval as the unit of expansion. Different
intervals in the same person give separate observations.

If the original partners inherited the same copy, a further carrier should fit the
alleles they imply, including at markers excluded from the new search. The additional
carrier may help distinguish alleles at positions where both initial partners were
heterozygous. Competing explanations include common local haplotypes, imputation,
endogamy, technical bias, incomplete coverage and the number of opportunities
to find a compatible person. A common allele at each position leaves phase
unresolved. Neither the direction of transmission nor religious identity is observable.

## Starting intervals and search population

1. Start forward from both medieval members of each of the 24 three-way overlaps
   in the placement pilot. Use the common span and withhold the modern person's
   genotype from the two-person template. That person's recovery is a selected
   positive check because the span itself was selected using that match.
2. Work back from all 56 pooled Italian Jewish–Ashkenazi matches that passed
   the earlier population timing study. Add the pooled four-person chromosome 7
   interval and the two shorter intersections on chromosomes 5 and 15 previously
   studied with Erfurt. Use modern templates alone. Treat the two Erfurt recoveries
   as selected checks. Keep overlapping starting intervals identifiable.
3. Start jointly from the 80 Tàrrega matches to members of the 13 Jewish panels
   and seek further carriers across panels. Keep the seven Tàrrega burials
   separate and include their previously identified relatives.

Search all other members of the same 325-person public panel and the 31 medieval
people used in the pilot. Search the 328 people in the historical roster with
mean dates of 1400–1850 CE, regardless of earlier kinship triggers. These dates
are a selection device. Retain full ranges, assay, damage and contamination
information. A later date or burial in Iberia supplies no evidence of conversion.
The Spanish, Italian, North African and Levantine comparison samples stay in the
search. Retain the distinction between the source panels and the broader
historical communities. Mask the major histocompatibility complex on chromosome
6 at 25–35 Mb and chromosome 8 at 7–13 Mb on GRCh37.

## Shared alleles and expansion

Use the 155,282 strand-aligned unambiguous positions common to the public
Behar array and the historical grid. Intersect with the archived imputation
positions where a medieval genotype is needed. The discovery set consists of
the 57,385 positions on the original pruned array, and the remaining 97,897
positions supply the check. Verify the latter directly against the earlier
matrix. Count the number actually usable in each interval. Use directly
typed modern genotypes and require a maximum posterior probability of at least
0.90 for each imputed medieval genotype. Use directly observed historical
alleles separately. Restrict the working grid to allele frequencies between
0.05 and 0.95 in the 325-person panel. These fixed frequencies supply a
background expectation, without fitting any target's match.

Where all starting genotypes are present, a homozygote determines the allele
under shared inheritance. Opposite homozygotes conflict. Exclude unresolved and
conflicting sites from the template and report the conflicts. A template
requires at least 32 forced positions and at most 2.5% opposing homozygotes
among jointly typed positions on each set. Keep all failed denominators.

* For a diploid candidate, require at least 32 comparisons on each set and
  at least four expected incompatible genotypes under random pairing, summing
  (1 − f)² for template-allele frequency f. Allow at most the greater of one
  incompatibility and 2.5% of compared positions on each set. Require fewer
  observed conflicts than expected among at least six check transversions.
* For directly observed ancient genotypes, compare the fraction of the two
  alleles agreeing with the template to f, giving a single sampled allele
  coded twice one vote. Sum the differences and divide by the square root of
  the sum of f(1 − f). Require at least 25 observations and a score of 2.5
  or higher on each set, plus positive excess on at least five check
  transversions. This is a screening score. Linkage precludes a normal-tail
  interpretation. Show direct observations for the imputed medieval candidates
  as a separate check. Require positive excess on the reserved markers and
  their transversions with at least 10 and 3 observations respectively for
  a medieval addition to propagate.
* Keep historical screening results separate by technology and source
  assessment. Flag provisional releases, missing authentication, contamination
  concerns and extreme G/C skew for review. Use the public annotation and
  the original release filters. A possible later connection always needs
  independent confirmation and remains terminal in this experiment.

First test each person against the original template. Every diploid discovery
pass can propose a second search. At previously ambiguous positions resolve
the allele using the new homozygotes, keeping the original forced alleles fixed.
Require at least one newly resolved discovery position. Recheck the entire
starting interval against every other eligible person who missed the first
discovery threshold. For each such person keep one path, preferring the parent
resolving the most discovery positions, then roster order. Freeze these choices
before consulting the check markers. Require both parent and child to pass
the checks and require the child to fit the original template on the check set
too. A failed parent ends its path. Stop after two additions. All paths
retain the same physical interval and their starting partners.

## Evidence checks

Tabulate opportunities, recovery of the selected examples and extensions by
round. Flag candidates already connected on an overlapping interval to a
starting member by the original 826 calls, the pilot's medieval segments or
the modern starting links. Separate these from additional observations.
Shared members and overlapping starts can rediscover one stretch. Also count
distinct recipients and merge overlapping accepted intervals within each
recipient and chromosome for descriptive reporting.

Test the aggregate recurrence of first-round discovery matches on reserved
markers for additional observations. Shuffle the check profiles within modern
panel, or within historical assay and broad coverage class (below or above
200,000 typed sites), separately from the medieval imputed samples grouped by
assay. Use the same permutation across intervals, fixing people ineligible
for that interval by comparison with the original eligibility mask. Use 999
permutations with seed 53475. Report the upper tail with a plus-one correction
and the mean count under exchange. Require a tail at most 0.05/3 in each
of the three target series before describing aggregate evidence beyond those
comparisons. This tests within-group predictability, including differences
in coverage and correlated errors. It cannot establish individual descent.
Second-round results remain exploratory.

For the forward medieval pairs also inspect the denser historical grid
across all 328 people. Use all available imputed positions with European
reference frequency 0.05–0.95. Alternate consecutive physical 250 kb blocks
between search and check, and apply the direct historical rule. Compare
against known allele-sharing simulations by replacing each observed allele
with the template allele with probability one half, retaining real missingness
and the original allele otherwise (one draw per opportunity, seed 107193).
Report recovery by assay. The dense screen overlaps the common grid and
cannot supply independent replication. Separate failure to detect a match
from lack of opportunity to test it.

## Documentary and maternal comparison

Check public genetic studies of the Majorcan Chuetas and the Portuguese
communities of Belmonte and Bragança for usable autosomal data. Keep
unavailable panels out of the denominator. Record published mitochondrial
lineages separately, with source, resolution and regional comparators where
available. Compare reported branch names with existing medieval records.
These are descriptive, selected examples. A branch label does not identify
a shared autosomal interval, a conversion or a particular medieval family.

## Implementation choices fixed before scoring

Use inclusive base-pair endpoints, ascending public row index then sorted medieval
ID for ties, even blocks for discovery on the dense grid, and the same
0.55 upper G/C warning as in the kinship audit (also flag below 0.45).
Retain the release warnings and estimates even when a reported field is missing.
The additional-observation shuffle excludes starting members and prior overlapping
links from both pools. Take each random permutation in cycle order, skipping
ineligible members of each cycle to give a permutation of the remainder.
The count includes all additional first-round person–start pairs passing both
screens in that series. Shuffle each person's entire check record, including
its callability. Report any dependence on overlapping starts. The full sample
of later people is a search population, with no claim of independent families.
