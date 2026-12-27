# Does the Tell Masaikh overlap start farther along chromosome 6?

The earlier comparison found six disagreements with the estimated
modern copy between 100,292,363 and 100,403,514 on GRCh37. B0047 has
two copies of the modern allele at each. In Tell Masaikh sample R3359.SG
four sites already have supporting reads for the alternative. The
original genotypes, 54 linked markers, Beagle estimates and earlier
search results have been examined. This follow-up is conditional on
that selection. The following rules precede the new comparisons.

## Historical reads

* Compare R3359.SG, Tàrrega ROQ4 and Erfurt I13865.AG directly with the
  homozygous calls of B0047. Extend the same marker alignment by a
  megabase on either side. Exclude heterozygous and missing B0047 sites.
  Outside the original interval this restriction may leave fewer
  sites and either copy may have changed. Use no inferred modern bases.
* Recover the public reads one run at a time. Use aligned normalized SRA
  for Syria and Erfurt if the build and identity agree. For ROQ4 map
  its two public single-end libraries to hs37d5 with BWA-MEM, remove
  duplicates and report each library separately as well as together.
  For primary alignments require mapping and base qualities of at least
  30. Remove seven terminal bases, repeat at two, and check transversions.
  Count each overlapping mate pair once per marker. Check transversion
  agreement with same-person high-confidence homozygotes and available
  single-allele observations. Flag disagreement below 99% at well
  supported identity sites. Use archive and homologous-site checks to
  distinguish sparse evidence from a source or strand problem.
* Show successive 250,000-base windows aligned at the last disagreement,
  the original prefix, the later interval, the separate Erfurt overlap
  and outside flanks. The main contrast uses one million bases on each
  side of the last disagreement. Exclude all six sites and the 54
  previously selected markers from that contrast. Also exclude the
  entire disputed prefix in a sensitivity check. At each covered
  marker count the fraction of reads disagreeing with B0047 and give
  each site equal weight. Keep depth, mismatch and opportunity counts.
  Treat one observed allele as a sample from either chromosome.
* Compare with 1000 Genomes European chromosomes at exactly the covered
  sites and repeat with the full panel. Use mean background mismatch
  minus observed mismatch as excess agreement, in percentage points.
  Compare right minus left within each person and then between Syria
  and Tàrrega. Recalculate on identical sites where both people have
  reads. Check whether the direction survives removing each quarter
  of a megabase in turn. Record the distribution of contrasts for
  other reference chromosomes on the same sites. These are descriptive
  controls. Shared ancestry, marker linkage and selection preclude
  interpreting marker counts as independent trials.
* The shorter Syrian model predicts a greater increase in agreement
  on the right in Syria than in Tàrrega, with a positive increase in
  Syria itself. Look for persistence with both trims, after omitting
  the disputed stretch, and on transversions. Require at least 20
  covered sites including five transversions per side per person
  for the primary comparison. Sparse or reversing checks leave the
  boundary unresolved. The original modern pair could also change
  which copy was inferred. Different second chromosomes or imputation
  errors can produce asymmetry. Erfurt's recorded overlap starts much
  later and its observations are a separate check.
* Count votes for the two proposed versions at the six sites and at
  the 54 previously chosen linked markers in each ancient library.
  A mixture permits two versions in one person. The 54 markers were
  selected using reference haplotypes and cannot date the difference.

## Recurrence and controls

Test the two six-base strings CTTAGA and TGCGAG on the same later
B0047 markers. Their combination with that background is a hypothesis.
Count opposing homozygotes among the 467 public Bray participants and
compare with the phased 1000 Genomes and Human Genome Diversity Project
panels. Keep a sitewise fit distinct from an estimated single copy.
Require all six sites and at least 95% of the later markers for the
main modern comparisons. Audit the previously estimated Beagle copies
in the Bray sample, including B0430, across runs with and without B0047
where available. Never select a copy by the six sites when examining
how the best later match extends to the left. Report ties and phase
instability. Check how often agreement across the first 250,000,
500,000, 1,000,000 and 2,000,000 later bases survives to the end.
Record the nearest opposing call on both sides of the proposed start.
These are bounds at typed markers. An exactly repeated endpoint needs
the same bounding markers and independent people.

Use the experimental consensus scanner with the directly typed pair
B0047 and B0418, then B0047 and B0462, in the 13,706-person historical
collection. Rank only on the part after the six disagreements, using
the two fixed frequency groups and the existing two-half, transversion
and continuity checks. Keep connected people and damage warnings
separate from isolated controls. Examine the diagnostic sites only
after selection. Distinguish a partial observation from a complete
version and report the number of sites the historical map can actually
test. Repeated names and the original people cannot supply replication.
No change to the historical networks, inferred origin, migration route
or date follows from compatibility or ranking alone.
