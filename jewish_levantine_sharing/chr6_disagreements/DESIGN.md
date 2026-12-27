# What could put all six chromosome 6 disagreements at one end?

The [reconstruction](../chr6_reconstruction/README.md) at 8c14d8f
identified six disagreements from 100,292,363 to 100,403,514 on GRCh37.
At each site R3359.SG from Tell Masaikh was imputed homozygous. ROQ4
from Tàrrega and both modern participants carry both alleles. The
estimated modern copies agree on the other allele. These six sites were
selected after inspecting 35 informative sites among 269. This is a
conditional model comparison. Keep the original interval and calls.

## Alternatives and tests fixed before further scoring

1. **Unchanged sharing and errors of phase.** Reuse the three blinded
   Beagle runs. Repeat the choice of modern copies without the first
   250,000 base pairs. For the observed interval start through the last
   discrepancy, and separately through the end of that first block, test
   all four fixed choices. Count mismatches between modern copies at
   every jointly typed site and incompatibilities with each available
   historical genotype at probability 0.99 or greater. Include
   transversions and distinguish the 269 joint sites. A single swap
   cannot make two identical heterozygotes both change their selected
   base. A joint swap could do so only if other intervening sites allow
   it. Check the entire stretch between the six sites and the first
   markers to the right that distinguish the choices. Report limits on
   exact fits. Do not infer a crossover point. Compare the existing
   toolkit's two-phased-person review with one ancient single allele
   at a time, in both orders. A repeat across orders is a sensitivity
   check. Record coverage and abstentions.
2. **A shorter shared segment or different local copies.** Count the
   two six-marker strings, their co-occurrence in reference people and
   other strings in the phased 1000 Genomes panel, by superpopulation.
   Compare with the product of marginal frequencies. Inspect typed
   genotypes in the remaining Bray panel as an unphased check. Estimate
   how many of the 35 tests discriminate between the modern copies and
   R3359 alone. Include the 1 Mb of flanking modern data to check whether
   modern agreement also ends here. A clean fit on the right is compatible
   with different ancestry on the left. It does not identify whose line
   changed, distinguish inheritance from local phase ambiguity, date a
   change or demonstrate descent.
3. **Isolated errors, mutation and linked alternatives.** Conditional on
   six equally likely error positions, enumerate the chance of a run at
   either end and anywhere, on all 35 and on the R3359-only opportunities.
   Repeat conditioning on the original and additional marker counts.
   These are illustrations under exchangeability. Linkage, selection
   and site-specific error make them unsuitable as discovery p-values.
   A single point substitution changes one site. Record required changes
   and the minimum physical span of a single replacement tract. Compare
   the direction of each change with canonical deamination. Distinguish
   base damage at a site from a downstream correlated imputation error.
4. **Historical read support and imputation.** Check the original
   allele coding against GRCh37, 1000 Genomes, the stored genotype
   probabilities, the 2M observations and the archived 1240K counts.
   Reuse the exact normalized SRA run ERR9856820 for the masked read
   comparison, verifying byte count, MD5 and SHA-256. Check the recorded
   chromosome 1 length, allele polarity, ordering, the published QC and
   replay the original trim and imputation on the covering reference
   chunk. Compare all six calls and nearby control markers. Keep a
   nonreproduction visible. Evaluate strict primary reads with mapping
   and base quality at least 30 after removing two or seven bases from
   each end. Retain counts at all six sites, including zeroes.
5. **Additional observations from the same library.** Among biallelic
   reference sites within the six-site span, set aside the six and find
   other alleles present on at least 95% of one six-marker string and at
   most 5% of the other across the reference panel. Require at least 20
   copies of each string. Define these markers without consulting the
   reads. Count strict read support for each pattern, including a
   transversion check. Also summarize one vote per read, recording mixed
   reads separately. A single read samples only one homolog. Reference
   linkage need not transfer exactly, and neither the data nor the panel
   are independent of the original imputation.
6. **Perturbations.** Run GLIMPSE2 on the frozen chunk containing the
   six sites. Use the original settings, stricter mapping and base quality
   with two and seven bases trimmed, and seven-base trimming with either
   the six sites or the full observed span masked. Repeat the strict
   seven-base runs with three fixed seeds (15052011, 13091, 40973).
   Report the called genotype, its probability and the probability of
   carrying the modern base. Report changes at other high-confidence
   homozygotes and the remaining informative markers inside the chunk.
   An opposite call at high confidence under a stricter filter would
   challenge robustness. Loss of confidence on removal of local data
   tests how much the inference depends on that data. Stable calls
   cannot rule out bias common to the reference, sample or method.

Use the public inputs, retained quality warnings and previously
calibrated limitations of the parent analysis. No new segment calls,
phasing algorithm, population assignment, network updates or change
to the 257 conditional bases follow from this comparison.

## Follow-up after the first fit

The two modern genotypes agreed at 30 of 30 positions through the last
discrepancy. Swapping both copies fitted all available historical calls
there. The selected modern copies also agreed at all 245 tested sites in
the preceding megabase. To distinguish the remaining explanations, keep
the fixed orientations and boundaries. Examine the following diagnostics
without using them to reselect the segment.

* Count sites and double heterozygotes in the continuous run of identical
  modern genotypes containing the six sites. Give the nearest typed
  disagreement on either side. Where a marker is missing for one person,
  keep it out. Compare all four assignments on the common markers in
  this run. Count conflicts between the selected pair and each
  historical genotype on the two original flanks separately.
* Test whether the two six-site patterns appear with the chosen
  continuation in phased reference chromosomes. Condition on each
  pattern separately. Test the nearest 1, 3, 5 and 10 modern markers
  on each side where exactly one participant is heterozygous. Count
  the matches to the selected copy and to the two other copies. These
  are fixed counts of reference chromosomes compatible with an
  arrangement. They are sensitive to sampling, population frequencies
  and reference phase. They cannot identify physical phase in the two
  participants. Use the genotype overlap with the original six sites
  as a separate check, without conditioning on the reference flank.
* Recheck the linked markers after excluding each reference
  superpopulation in turn. Require 20 copies of each string in the
  remaining panel. Treat a smaller count as unassessable. Give the
  exact reference denominators. Diagnose unequal allele sampling with
  read counts at other imputed heterozygous sites inside the imputed
  interval. Do not use ideal independent sampling as a likelihood for
  the historical alternatives.

### Conditional read-sampling calculation

The 22 strict additional observations all supported the historical
pattern. At each of the 18 positions they cover, all 29 reference
chromosomes with the other six-site string carry the opposite allele.
To show what this rules out under ideal sampling, calculate the chance
of seeing zero opposite observations at specified observable fractions
of 0.05, 0.10, 0.25 and 0.50. Show the effect of counting one observation
per site and restricting to transversions. Treat this as an illustrative
independent-draw model given the markers. It neither measures contamination
nor establishes that the ancient chromosome had the reference pattern.
Do not combine its probabilities with the exchangeability illustration.
