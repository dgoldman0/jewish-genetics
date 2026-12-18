# Measuring shared DNA between living communities

The [registered comparison](DESIGN.md) uses the fraction of segments reaching 12 centimorgans (cM) to test for later contact. Total length per pair and the count of segments reaching 12 cM per pair are secondary outcomes. The [absolute count comparison](COUNTS.md) and [check against earlier medieval matches](OVERLAP.md) are exploratory. We specified each after seeing the primary results.

## Participants and marker sets

We used the public khazar3 array from [Behar et al.](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf) and the [participant assignments](../04_sepharad_segments/outputs/people.tsv) from the earlier Tàrrega comparison. That study documents [the geographic assignments and array reconstruction](../04_sepharad_segments/METHODS.md). Ten Italian, fifteen Moroccan and ten Turkish Jewish participants each contributed 18 comparisons, nine with western and nine with eastern Ashkenazim. The controls included 19 Italians from the north and center and 24 from the south, all from non-Jewish panels, and all 153 distinct pairs within the Ashkenazi group. The [pair table](outputs/pairs.tsv) includes zeroes for pairs with no qualifying segment.

The [input manifest](outputs/inputs.tsv) records the public sources, file sizes and SHA-256 checksums. We checked the genotype archives, the participant order and the GRCh37 coordinates against the earlier search. The new search reads only the modern genotypes and maps. All 22 autosomes contribute to the [map](outputs/map.tsv), with 94,891 markers for identifying segments and a disjoint set of 97,897 for checking them.

## Identifying a shared segment

We reused the earlier [two-state diploid hidden Markov model](../04_sepharad_segments/scan.cpp). At each marker it compares the likelihood of one chromosome copy shared by descent with that of two unrelated diploid genotypes under Hardy–Weinberg proportions. A mixture of 0.8% of the unrelated likelihood allows for error. Missing genotypes give equal likelihoods. The initial probability of sharing is 0.015. Entry and exit rates are 0.004 and 0.08 per cM. For a gap of length d, the transition probability at rate r is 1 − exp(−rd), with bounds of 10⁻¹² and 0.49.

We estimated allele frequencies from all 325 people, with bounds of 0.01 and 0.99. For the alternative analysis we averaged two estimates, one from the focal group and one from the western or eastern Ashkenazi comparison group. Each estimate adds 20 allele copies distributed according to pooled frequency and uses the same bounds. For the within-Ashkenazi control the focal group includes all 18 participants.

[The search](search.py) retained contiguous runs with posterior probability at least 0.80 and length at least 8 cM after rounding to 0.001 cM. We then required at least 75 jointly called check markers within the interval and opposite homozygotes at no more than 1% of these positions. Linkage between markers limits the independence of this check. The [candidate list](outputs/segments.tsv) records both accepted and rejected runs.

For the [continuity check](outputs/continuity.tsv) we independently permuted the diploid genotypes among participants in each focal group in 1 or 2 cM blocks. We interpolated genetic distances for check markers and used the same permutation for both sets of markers in each block. All Ashkenazi genotypes stayed fixed. Across 99 draws for each group and width, the largest counts were three segments for Italy, two for Turkey and one for Morocco. All three observed counts exceeded every shuffled count. The shuffles can disrupt both ancestral matches and other long-range associations.

## Detection and length errors

We used [1000 Genomes](https://pubmed.ncbi.nlm.nih.gov/26432245/) phased GRCh37 genotypes from the 20130502 release. The [public roster](../03_eastern_affinity/outputs/aadr.tsv) supplied 20 individuals each from the CEU and TSI panels. On chromosomes 1, 6, 12 and 22, [the calibration](calibrate.py) checked discovery positions and alleles against the archived reference and alternate alleles. All discovery positions and more than 98% of check positions on each chromosome were [available](outputs/reference.tsv). Both people in each trial use the same coding at check markers, so interchanging the two alleles leaves the opposite-homozygote test unchanged.

For each length and chromosome we drew 250 pairs of distinct people, choosing one chromosome copy in each at random. We copied the first person's haplotype onto that copy in the second person, retaining the second person's other copy. We drew the start uniformly over the positions that allowed the complete interval to fit on the map. We searched the same pair before and after insertion. Of qualifying calls covering at least half the interval, we kept the one with greatest overlap. One of the 11,000 unmodified comparisons met this criterion.

The [calibration table](outputs/calibration.tsv) records recovery by chromosome at 8, 12, 16 and 20 cM. We combined equal numbers of trials across chromosomes. At the exact 8 and 12 cM thresholds the search recovered 192 and 195 of 1,000 insertions respectively at their nominal cutoffs. Shortening the ends of a segment can move it below a cutoff. The [pooled rates](outputs/capture.tsv) include errors in both directions. Four chromosomes from two European panels provide an approximation to ascertainment in the study populations.

## Participant comparisons

For Italy versus Morocco and Italy versus Turkey we shuffled the community labels 19,999 times, keeping all 18 Ashkenazi comparisons together for each participant. The seed was 221206. For each outcome we added one to the number of differences at least as large as observed and divided by one plus the number of valid draws. Twenty-four of the Italian–Moroccan draws had an empty denominator for the fraction reaching 12 cM. All other outcomes used all draws. The [tests](outputs/tests.tsv) describe these sampled individuals. The [sensitivity table](outputs/sensitivity.tsv) includes both Ashkenazi halves separately, the alternative frequencies, all discovery calls and individual omissions. No cross-community pair exceeded 100 cM.

## Expected lengths and power

The calculation follows the relationship between recombination, common ancestry and shared segment lengths discussed by [Ralph and Coop](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.1001555) and [Palamara and Pe'er](https://pubmed.ncbi.nlm.nih.gov/23812983/). We used the [registered population histories](DESIGN.md) as assumptions. For each generation t we multiplied the probability that the two lineages had yet to coalesce by the conditional probability of coalescence in that generation. The conditional probability is zero in separate populations and 1/(2N) in a shared population of effective size N.

For a chromosome of length L Morgans, recombination along the two lineages has Poisson rate 2t per Morgan. The expected number of uninterrupted segments at least x Morgans long, for x ≤ L, is

```
exp(−2tx) × [1 + 2t(L − x)].
```

The first term inside the brackets accounts for the chromosome start. The second counts expected starts from recombination far enough from the other end. Chromosomes shorter than x contribute zero. We summed over observed chromosome spans and generations 1 through 1,500, weighting by coalescence probability. We took differences at successive length boundaries, beginning at 4 cM and placing subsequent boundaries midway between tested lengths. Each bin uses the nearest length's empirical recovery rates. The final bin begins at 36 cM.

[The simulations](histories.py) combine the expected counts for lineages with and without later contact before dividing the expected count reaching 12 cM by the count reaching 8 cM. Given 56 detected segments, we used that ratio as the binomial probability in 10,000 repetitions for each of 180 scenarios, with seed 121206. Detection requires a count strictly above the 95th percentile of the corresponding older history. For the reference history the minimum count is eight. The [scenario table](outputs/scenarios.tsv) records ties at the observed count, simulated frequencies and exact binomial probabilities. Treating segments as independent overlooks shared people and ancestors and can overstate power. The [registered decisions](outputs/decisions.tsv) keep measurement quality, evidence for contact and power to detect it separate.

For the [absolute predictions](outputs/absolute.tsv) we counted four possible chromosome-copy pairs per diploid pair and used all 180 Italian–Ashkenazi and 153 within-Ashkenazi pairs. The latter can coalesce on the Ashkenazi branch from generation one. We repeated the calculation with true lengths below 8 cM excluded and with perfect recovery above each threshold. Across older histories the effective sizes giving the closest expected counts to 56 were 600, 425 and 125 for separations of 32, 35 and 45 generations respectively. These values illustrate the sensitivity to population size. The model misses the within-Ashkenazi long-segment count.

The [omissions](outputs/leverage.tsv) remove each participant, chromosome, matched Italian pair or connected cluster of overlapping Italian intervals in turn. For the [medieval overlap check](outputs/overlap.tsv) we compared coordinates with the archived Erfurt and Tàrrega segments of either modern participant. Any overlap, including a shared endpoint, removed the entire modern segment. All original pairs still contribute to the denominator.

## Reproduction

For a compact audit run `python3 -B verify.py` here with NumPy and SciPy. It checks the tracked inputs and summaries, recomputes permutations and scenarios, and checks binomial probabilities and ideal recovery counts by direct summation. To rebuild the derived tables and figures from the seven workstation tables, run these commands here. The recorded build used Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2 and Matplotlib 3.10.6.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B summary.py
python3 -B histories.py
python3 -B counts.py
python3 -B overlap.py
python3 -B figure.py
python3 -B verify.py
```

A full search first requires the [earlier public reconstruction](../04_sepharad_segments/METHODS.md), including `work/discovery.npz`, `work/observed.npz` and the imputed chromosome files used for allele metadata. Place the four indexed biallelic chromosome files listed in the manifest under `shared_public/refs/1000g_phase3_b37` in the repository root. The calibration uses `tools/mamba_bio/bin/bcftools` there. On the workstation we used Python 3.11.18, NumPy 2.4.6, h5py 3.16, bcftools 1.25 and G++ 15.2. Run these commands from the study directory before the compact build.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B search.py
nice -n 15 python3 -B calibrate.py
```

The search used six workers and took 50.34 seconds with peak memory of 1.35 GiB. Calibration took 15.86 seconds with peak memory of 175 MiB. A repeat took 49.74 and 14.53 seconds respectively and reproduced all seven workstation tables byte for byte.
