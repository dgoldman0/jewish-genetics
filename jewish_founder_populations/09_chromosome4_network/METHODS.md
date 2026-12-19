# Chromosome 4 measurements and reproduction

The [design](DESIGN.md) fixes the public panel, interval and controls before scoring. Three exploratory questions followed the corresponding observations. They concern [the short matches](PARTIAL.md), [unused markers](UNUSED.md) and [similarity outside chromosome 4](CONTEXT.md). The [manifest](outputs/inputs.tsv) records file identities, public sources and SHA-256 checksums.

## Fixed interval and chromosome copies

The original pair comprises indices 216 and 87 in the [325-person roster](../../medieval_jewish_diaspora/04_sepharad_segments/outputs/people.tsv), respectively Italian Jewish and western Ashkenazi. The frozen pooled interval spans 148,727,355–170,175,324 base pairs on GRCh37 chromosome 4. Its genetic length is 22.92504 centimorgans on the [1000 Genomes](https://doi.org/10.1038/nature15393) map. We retained two million base pairs on each side for phasing. The nearest incompatible homozygotes on the left lie 0.71 centimorgans outside the interval. None occurred among the 108 [jointly typed right-flank sites](outputs/flanks.tsv). The search endpoints are estimates.

We retained unambiguous biallelic variants matching the public reference by position and alleles, allowing strand complement and reversal. We checked the original two grids against the full 325-person panel. The [1,720 interval sites](outputs/grid.tsv) include 641 search, 620 check and 459 additional sites. We aligned the second array by unique identifier and alleles, checking available AADR positions. All [438 common marker identifiers](outputs/locations.tsv) and positions agree with the phased reference, including 258 also mapped in AADR. The frequency correlation of 0.966 includes the flanks and the 18-person Ashkenazi comparison group. The earlier genome-wide check yielded 0.8981 against a 0.90 requirement.

We used [Beagle 5.5](https://doi.org/10.1016/j.ajhg.2021.08.005) in two panels, one for each participant, with the 1,772 remaining Behar participants and one member of each of 192 simulated pairs. The six [runs](outputs/phasing.tsv) used three seeds per participant and a single computational thread per run. Every observed genotype had to equal the sum of the two output alleles. At missing sites we omitted the inferred genotype from scoring. The best of four copy pairings on search markers was fixed for the other markers. The margin is the improvement in agreement over the better of the two single-copy substitutions. The minimum number of copy-label changes comes from dynamic programming over four states, with a cost of one per changed label. Sites permitting no match or missing either call add no constraint.

Controls draw phased chromosome copies from 404 public participants in four 1000 Genomes reference panels (CEU, TSI, IBS, GBR). Every set of four copies comes from four different people. With copies S, X, Y and Z, the first person carries S and X. The second carries Y and either S, S followed by X at the midpoint, or Z. Outside the test interval the second carries Y and Z. Each side takes the actual participant's missingness. The groups of 64 compare full sharing, a switch, and unrelated donors. The donors and study populations differ in ancestry and haplotype frequencies. Three seeds test algorithmic stability on the same people.

## Recurrence and relatedness

The [genotype screen](outputs/carriers.tsv) uses only positions where a common allele is determined. Each row gives the best result in one of three searches per person. The best qualifying window minimizes the proportion of conflicts, then maximizes coverage by count, then follows window order. Half intervals use the genetic midpoint. The sliding search uses 16 windows of eight centimorgans, including the far end. The Behar row index and the retained Bray sample index are specific to each array. The 325-person roster uses its own index. Behar row 511 is roster index 62, grouped as Romanian Jewish.

The [carrier controls](outputs/trials.tsv) use all 192 sets as S/X and S/Y, with S/Z as the carrier. The unrelated genotype is Y/Z from the preceding set. Both tests sample actual third-person missingness on the appropriate array. For the [third-person phasing](outputs/third_phase.tsv) each array has its own panel with the original pair absent. Each includes 192 S/Z carriers. Displaced phased S/Z donors provide a separate negative control. The [copy summaries](outputs/third.tsv) condition on the selected eight-centimorgan window. The six successful real windows intersect at 163.442124–166.442124 centimorgans. The additional 2,705 filtered Bray sites across the full interval lie outside the original marker alignment. The six-person comparison uses complete calls in their intersection. The eleven candidates also provide 25 pairs with at least four centimorgans of overlapping windows. Of these, 21 pass the extra-site compatibility rule. These pairs share participants and markers.

The comparison outside chromosome 4 regenerates the [first study's grid](../01_founder_ancestry/scan.py). For a genotype count x and cohort allele frequency p, standardize x by subtracting 2p and dividing by the square root of 2p(1−p). Replace missing standardized counts with zero. Average the product for each pair across eligible positions. The [15 pair values](outputs/similarity.tsv) are relative similarities within this cohort. Genotypes in the [12 cross-array comparisons](outputs/discordance.tsv) differed at 46.8–47.9% of jointly called positions outside chromosome 4.

The [network search](outputs/edges.tsv) applies the [previous detector](../08_italian_ashkenazi_dates/METHODS.md) to each of the 28 modern participants against the rest of the 325-person roster, searching each unordered pair once. The 488 retained edges reproduce all 196 previously accepted segments in the three comparisons among those 28. We count distinct people for each pair, excluding the two partners themselves. The [rank](outputs/ranks.tsv) includes ties and the focal pair in both numerator and denominator. The main comparison omits chromosome 4. The sensitivity test also omits every chromosome carrying a qualifying direct match for that pair.

## Reproduction

The full calculation requires the staged public resources in the manifest, Python 3.11, NumPy, pysam, Java, the archived Beagle jar, PLINK 1.9, a C++17 compiler with OpenMP and Matplotlib. Run these commands here on the workstation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
python3 -B align.py
python3 -B reconstruct.py
python3 -B network.py
python3 -B markers.py
python3 -B carriers.py
python3 -B third.py
python3 -B partial.py
python3 -B unused.py
python3 -B context.py
python3 -B analyze.py
python3 -B verify.py
~~~

The phased runs took about 2½ minutes per batch on the study workstation. The initial separate one-run test took 138 seconds. The optional reconstruction flags allow a pilot and its reuse. The compact verifier checks the available sources, all saved rules, network measurements and simulation summaries. With the staged calls present it also recalculates copy scores. Large genotypes and phased outputs remain in the untracked work directory.
