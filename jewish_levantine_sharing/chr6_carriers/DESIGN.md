# Can another historical person or an overlapping pair extend the chromosome 6 match?

The [earlier dating test](../chr6_dating/README.md) found no matching
reference chromosome after the six disagreements. Two separate
questions remain. Can the public historical collection supply a dated
example of the proposed copy? Do other segments crossing the same
positions allow one shared copy with the original people?

Prior information at 280d24e includes the two modern windows, the
regional network lookup and the shorter Tell Masaikh–Erfurt comparison.
These motivated the tests. Reuse the original calls, thresholds, public
sample reviews and copy assignments. No new imputation, segment calling
or assignment of ancient phase. Use GRCh37 base positions throughout.
Never join cM coordinates across maps.

## Historical search

* Use the 13,706 distinct genotyped people in the public 41-panel
  collection. Retain one row per person, exclude template members,
  check alias identities and use the collection's own dates, assay and
  review fields. R3359.SG is present in this collection, ROQ4 is not.
  Search all dates. A reported range ending before 680 CE is required
  for a claim that an individual predates the burial at Tell Masaikh.
  An earlier mean alone gives a triage label. Flag damage, holds,
  unavailable quality data and possible relatives before interpretation.
* Use the packaged locus inventory on the merged historical release
  and the two alternative panels with their own pedigree evidence.
  Include the three survey comparisons as one separate screen on the
  survey map. Keep the panel minimum of 4 cM. Include both family
  settings. A positional intersection nominates a comparison only.
* Run the existing experimental consensus scanner on R3359.SG and
  ROQ4. Use the interval after the final disagreement, 100,403,515
  through 106,369,045, as primary. Restore the full segment, remove
  the first 250 kb, and inspect the 102,609,098–106,350,725 Erfurt
  overlap separately. The last comparison is a sensitivity check
  even if it falls below the minimum genetic length on a given map.
  Include the Norwich–Tàrrega chromosome 4 positive comparison
  (SB676.SG and ROQ2, 11,285,331–17,224,345) and check I14903.AG.
  Check I13865.AG as a partial comparator outside the template.
* Use high-confidence diploid genotypes at probability ≥0.99. Match
  alleles to the historical grid and reproduce prior fixed bases.
  Estimate reference frequencies in family-isolated profiles from
  the Middle East, Roman Anatolia, Mediterranean and medieval
  Mediterranean panels excluding the defining people and controls.
  Repeat independently using Roman Italy, Roman Iberia, Roman Balkans,
  Aegean/Anatolian Bronze Age and Punic/Greek Mediterranean panels,
  excluding the first group. Retain default scanner thresholds,
  including alternating 250 kb blocks, z ≥2.5 and transversion z >0
  on each half, coverage, mismatch against each carrier relative to
  background and continuity. Count testable profiles and exclusions.
  Measure the top profiles on markers shared with the four-person
  reconstruction and the remaining historical markers separately.
  These are descriptions on related data.
* Require continuity with both carriers under both frequency choices,
  support in the 250 kb trim, a top-three full-marker rank in the
  primary run, adequate calls, compatible dates and clean source checks
  before advancing a candidate. Check actual observations, independent
  evidence and sample provenance before treating any earlier candidate
  as a chronological constraint. Do not equate a screen with inheritance.
  Inspect failures at each step even when no one qualifies.
* Check power with simulated single alleles on actual missingness
  patterns. Draw up to 32 people per band of 50–199, 200–499 and
  ≥500 called primary historical markers from West Eurasian backgrounds.
  Keep the native profile as a control. Simulate one inherited copy
  by assigning the template allele independently half the time where
  it is forced and called. Test an analogous left-half-only insertion.
  Keep the rest of the chromosome and the primary frequency set intact.
  Use a separate scan. These idealized controls assess sensitivity
  to sparse observations and short sharing. Report limited sensitivity
  whenever fewer than 80% of complete insertions pass continuity in a
  band. A negative result cannot exclude carriers in unobserved DNA.

## Pairs and possible extensions

Use the [two stored modern entries](../outputs/entries.tsv) M29392
(B0258 and B0458 with ROQ4) and M13692 (B0047 and B0168 with
I13865.AG). Compare the four overlapping Erfurt pairs between family
blocks on the main and exploratory maps. Report both published spans
for I13865.AG with ROQ4, including their intersection with the
R3359.SG–I13865.AG interval. Preserve the earlier result for I13865.AG
separately. Do not infer a single three-person tract from two pair tests.

1. Check each pair across its own reported interval. Separately test
   its intersection with the primary interval. Compare both members
   separately and together with the alleles required by the two
   historical people and, where available, the four-person reconstruction.
   At a forced allele a homozygote for the opposite allele rules out
   sharing at that position under exact calls. A heterozygote allows
   either copy. Check all joint genotype constraints, including
   discordance within the new pair at previously unresolved positions.
2. Separate the original marker map from withheld positions outside
   that map. Count transversions on each, repeat historical comparisons
   with probability ≥0.999, check contemporary chip calls directly
   and verify the original B0418–B0462 and I13865.AG results. For
   each modern pair distinguish compatibility with its nominated
   medieval person from compatibility with the proposed shared copy.
   Check both modern pairs against each other where they overlap.
   Report conflicts against the fixed estimated modern copy beyond
   the shared historical markers, using the three existing Beagle runs.
3. Locate exclusions along each intersection, including the first
   and last conflicts, and report how far a continuous extension
   could run before an incompatible marker. These bounds do not
   establish biological breakpoints. Require zero joint conflicts
   for exact compatibility. More than one adverse marker including
   a transversion or a conflict on each grid weighs against promotion.
   Classify weaker or sparse evidence separately. If an interval
   survives, use the toolkit's phase review before inferring a shared
   copy. Keep limited phase sensitivity and reference dependence
   explicit. No new date follows from a compatible stretch alone.
