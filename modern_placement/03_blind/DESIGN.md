# Can medieval relatives predict sharing in a wider modern sample?

## Registration

The unit of interest is a chromosome interval shared by two medieval people. We
ask whether an initial match predicts agreement on separate markers in the same
person, and how much information a second medieval relative adds. Patterns
shared across the Mediterranean, close kin within a sample, imputation errors
and technical differences between arrays could also produce recurrence.
A match alone cannot establish descent, community membership or conversion.

Use the repository as of 2958068. Keep all new results on ROQ12, revised
pedigrees and additional read-level audits outside this experiment. The new
burial could later supply a prospective test wherever a relative has informative
measurements. The search below uses archived data only. It registers the
comparisons before scoring. The starting counts and previous study results
are known.

## Sampling and blinding

Use the five medieval pairs from the previous placement study and the Tàrrega
pair ROQ2 and ROQ13. Of their 219 archived phased segments, 54
do not overlap any of the 163 previous placement starts or the 53 earlier
Italian Jewish–Ashkenazi study intervals. Retain these 54 in full. Their
inclusive GRCh37 spans merge into 39 regions across 22 autosomes. These are
additional intervals from previously studied people. The choice of families
reflects earlier discoveries.

1. Rebuild the intervals from the archived coordinates and freeze the medieval
   allele requirements and their hashes before examining modern matches.
   Record the original dates, source assessments, assay, coverage, read
   damage, contamination fields and allele alignment checks. Hold the old
   imputation panel fixed. Keep one record per person.
2. Withhold all population annotations for the new Behar sample until the
   unlabelled results and scoring code are locked in Git. Select by array row
   alone, excluding the original 325 of 1,774 people. Use those 325 only for
   fixed frequencies, alignment and replay of the 24 selected positive checks.
   The new search covers 1,449 rows. Some participated in other studies of
   different intervals. This is blinding to labels during scoring, with an
   existing public dataset.
3. In a separate analysis use 467 previously retained Bray participants
   (GSE23636). Their sampling background is known. Require unique chromosome
   and marker ID alignment to the reference map, unique coordinates, and
   unambiguous allele pairs. Record the alignment against the original Behar
   sample and European reference, comparing shared positions on both arrays.
   Treat Bray as exploratory given the earlier frequency check of 0.8981
   against a threshold of 0.90. Check for potential duplicates between
   arrays and within the new cohorts at up to 5,000 evenly spaced common
   markers outside all 39 regions. Flag greater than 98% exact agreement
   over at least 2,000 calls. Retain full denominators and report any dependence
   on flagged records. A positive result confined to one array requires
   further study.

## Frozen search rule

Use the [previous placement gates](../02_snowball/DESIGN.md) for diploid
candidates and archived imputed medieval genotypes. At a posterior maximum of
at least 0.90, either homozygote fixes the allele if both partners are called
and compatible. Exclude opposite homozygotes and unresolved sites. A single
person used alone determines the allele only where homozygous. Exclude the
two previous masks on chromosomes 6 and 8. Require at least 32 determined
positions and at most 2.5% conflicts among jointly called markers in each
medieval template. Keep all failed denominators.

For Behar, retain the old split of 57,385 discovery and 97,897 check markers
before filtering. Compare all original check genotypes with the archived
array. Retain frequencies of 0.05–0.95 in the original 325. For Bray use all
aligned positions on the historical grid, assigning shared positions to
the same set as in Behar and Bray-only positions to discovery in even
250 kb blocks and checks in odd blocks. Use European reference frequencies
of 0.05–0.95 for Bray. Require positive orientation and frequency correlation
above 0.90 with the corresponding large reference sample on each platform.
Report alignment with the smaller Ashkenazi reference separately.

A candidate needs at least 32 comparisons and four expected conflicts
on each marker set. For required allele frequency f, expected conflicts
sum (1 − f)² over called sites. Allow at most the greater of one conflict
or 2.5% of called positions on each set. On at least six check transversions
require fewer conflicts than expected. Preserve all check outcomes including
missingness. For surviving candidates show the two genetic halves separately,
requiring at least 12 check markers and fewer conflicts than expected in each
half as a descriptive continuity check.

Long original segments may have broken up. Also screen fixed eight-centimorgan
windows stepping four centimorgans from the left endpoint, adding the final
right-aligned window, using the archived genetic map. Exclude duplicates of a
full interval. This secondary search reports all opportunities and merges
overlapping discoveries per person and region. Keep the original boundaries
for each prediction and report full spans separately. Short windows and
individual hits remain exploratory.

## Tests

* **Recurrence.** On full Behar spans, shuffle each whole check profile within
  its source population 999 times (seed 14904). Use the original detailed
  population field and broad group together, keeping unknown labels as
  supplied. For Bray use one exchange group. Count each modern person once
  per merged region if discovery and check agree on the same interval.
  Report the observed count and the plus-one upper tail. Repeat descriptively
  on windows and on the subset of Behar groups with at least ten members.
  A high count can reflect linked markers, population structure or correlated
  errors. The comparison estimates how well agreement persists in the same
  person. It gives no individual false-match probability.
* **Value of a second relative.** At identical coordinates compare the pair
  with each partner alone. Use the same modern pool meeting the discovery
  information requirements for all three searches and the paired check
  coverage requirements, with at least 90% of required positions observed
  for each. Require at least 100 eligible modern rows per interval. Rank each
  search by (discovery conflicts + 0.5) / expected conflicts, lowest first,
  then array order. For the top 1% (rounded down) measure 1 − observed /
  expected conflicts against the same paired check template. This evaluates
  prediction of the alleles inferred for the shared copy. Compare the pair
  with the mean of the two single-person searches, reporting both separately.
  Average intervals within region, regions within chromosome, then chromosomes
  equally. Use 9,999 chromosome sign flips (seed 14852, plus-one upper tail).
  Require at least ten chromosomes, improvement over each single partner on
  average and positive gain at check transversions. Rank selection uses
  discovery values only. Repeat descriptively in Bray.
* The two full-span Behar tests each require one-sided p ≤ 0.025. Report
  dependence on any one family or chromosome. Treat the second test as
  conditional on the chosen pairs and imputed check templates. Do not
  interpret it as demonstrating an intact inherited chromosome.
* **Historical specificity.** Compare the same top 1% picked by the pair
  against the common eligible pool at held positions using directly observed
  medieval alleles. At each position subtract the pool's mean modern allele
  fraction from the selected mean and multiply by twice the difference
  between the medieval partners' mean and a contemporary comparison mean.
  This estimates the extra agreement in the selected group, in percentage
  points after multiplication by 100. Use at least one observed partner,
  two comparison people and one selected call at each site. Require 30 such
  sites per interval, separately six for transversions. Average with the
  same region and chromosome weights. Keep comparison populations and
  assays separate. Compare also with other people from the two Jewish
  cemeteries excluding the pair. Imputed and observed evidence overlap.
  Direct agreement specific to a family would have to exceed both regional
  and same-community comparisons, including at transversions.
* Choose regional comparisons from the public historical roster with mean
  dates 1100–1450 CE, Pass assessment and at least 200,000 typed markers
  on the 1240k panel. Use Germany, Spain, France, Italy, Greece, Turkey
  and Lebanon where available. Exclude records flagged for extreme base
  composition or contamination by the previous audit. Keep missing fields
  visible. Report results per country and assay and the pooled geographic
  comparison, weighting countries equally among those with usable estimates.
  Require positive pooled and same-community differences on both marker
  sets and positive lower 95% chromosome bootstrap limits for all four
  before interpreting a family-specific excess (1,999 draws, seed 1348,
  at least ten contributing chromosomes each). Check dependence on the
  laboratory method. Geography alone supplies no religious classification.

After the lock, describe recurrence by the published population labels,
including missing or batch-only entries. Describe where samples were collected
or how they were grouped only to the resolution of the public release.
No geographic ranking or inferred identities for individuals are planned.
