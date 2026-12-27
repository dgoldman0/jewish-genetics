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
