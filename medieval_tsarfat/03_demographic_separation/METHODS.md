# Methods and reproduction

The [design](DESIGN.md) was committed as `6744e1c` before the new comparisons. It records the earlier findings available when the tests were chosen. The [decision table](outputs/decisions.tsv) gives the observed value, criterion and outcome for each test. All data are public. The [input manifest](outputs/inputs.tsv) records accessions, byte counts and SHA-256 digests.

## People, dates and assays

[The roster](outputs/roster.tsv) lists 17 people and 18 profiles. The Tàrrega source is [Pallarés-Viña et al., Table S1](https://doi.org/10.3390/genes17030358), accession PRJEB107193. All four people passed the published screening and capture assessments. The merged calls combine enriched and shotgun data. Separate capture calls allow the same four people to be compared on a second set of observations. ROQ1 and ROQ7 have lower bounds below 95% in their reported mitochondrial match intervals. The source retained both. The analysis omits each person in turn.

For Erfurt, [Waldman et al., Data S2](https://doi.org/10.1016/j.cell.2022.11.002) and the [Allen Ancient DNA Resource (AADR)](https://doi.org/10.7910/DVN/FFIDCW) release v66.p1 supply the sample assessments and chronology. The archived sequencing inputs include PRJEB53475 and PRJEB106907. The roster preserves calibrated ranges for I14737, I14741 and I14851 and the contextual range 1250–1400 CE for the remaining profiles. A precise death year cannot be assigned to I14852 from her individual burial. Sampling gaps in the simulation represent alternative assumptions about the two groups.

The original 1240k capture profiles carry the suffix `.AG`. I13863 and I14741 also have Twist capture data in their combined `.AG.TW` profiles. One check removes them both. The study repeats the substitution of I14852 with her combined and 1240k profiles separately. Her combined profile passes the release assessment with a mitochondrial match warning of 0.954–0.978. Published and release damage fractions, mitochondrial intervals, male X contamination estimates where available and quality warnings remain separate in the roster. The independent read audit reports first-base C-to-T percentages. The [underlying segment analysis](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) masked five terminal bases for Tàrrega and two for Erfurt before imputation.

The [sample table](outputs/selections.tsv) lists all restrictions. Kin pruning retains one person from each of I13863/I14851 and I14741/I14903 in all four combinations. The long-run restriction removes I14736, I14739 and I14741. The coverage restriction uses the number of observed markers on the 1240k panel and applies to segment and homozygosity analyses. All summaries exclude the closely related ROQ7/I14852 pair itself. The primary sample also excludes the earlier Norwich burials, the three Iberian-associated Tàrrega individuals and the eastern European–shifted Erfurt subgroup.

## Alleles and map

The grid contains 1,145,078 unique biallelic autosomal GRCh37 positions after excluding ambiguous allele pairs and duplicate positions. The marker order, physical positions and 209,767 transversion labels match the AADR 2M compatibility file. The [call counts and hashes](outputs/calls.tsv) cover the roster plus four Tàrrega capture profiles. Each Erfurt core profile matches its corresponding row in the earlier public extraction of 115 genomes byte for byte.

The [genetic map](outputs/map.tsv) spans 3,537.008 cM. The archived segment caller used the [1000 Genomes 1240k reference](https://doi.org/10.5281/zenodo.4992532). Of 2,210 segment endpoints, 1,330 match a grid position exactly and agree within 0.001 cM, 862 lie between adjacent markers with compatible genetic coordinates and 18 extend less than 0.004 cM past a terminal marker. Physical positions define inclusion in segments. Repeating the block calculation with genetic distances from the AADR compatibility file gives the same point estimates and standardized values of 7.20 on all sites and 1.63 on transversions.

At each site with at least two observations per group, let p and q be the frequencies of the same allele in n and m observations. Following [Bhatia et al.](https://doi.org/10.1101/gr.154831.113), the Hudson estimator divides the sum of (p − q)² − p(1 − p)/(n − 1) − q(1 − q)/(m − 1) by the sum of p(1 − q) + q(1 − p). The [block totals](outputs/blocks.tsv) partition each chromosome into 5 cM windows. For each occupied block with fraction w of eligible sites, the pseudovalue is the full estimate plus (1 − w)/w times the change from the deleted estimate to the full estimate. The variance is the mean squared deviation from the site-weighted center, with each squared deviation multiplied by w/(1 − w).

For the common-site comparison we intersect the eligible sites for merged and capture-only Tàrrega with the ten original-capture Erfurt profiles. All four choices of Tàrrega and Erfurt assays use those sites. Within Erfurt, each unique division into six against six uses its own eligible transversions. The median estimate is −0.00018 and the 95th percentile is 0.00508.

## Shared segments and runs of homozygosity

We reconciled lengths from [1,105 archived segments](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv) with counts and rounded totals in all [496 pair records](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_pair_summary.tsv) at 8, 12, 16 and 20 cM. The tables use W for the western group and E for the Erfurt core. WW and EE count each unordered pair once. WE includes every cross-group pair. The [individual runs](../../tarrega_erfurt_kinship/02_hap_roh_bottleneck/outputs/haproh_segments.tsv) enter half-open intervals by length, with zeroes retained in person means and medians.

For each [ordered pair](outputs/mismatches.tsv) we compared one observed allele in the focal person with the partner’s allele and with the proportion of differing alleles among other core members at the same locus. Both partners and at least two alternatives had to be observed. Within Erfurt we used both orientations. Across groups the western person was always focal. We subtracted the partner-minus-alternatives difference outside the called segments from the corresponding difference inside. The two transversion comparisons contain 101,738 within-Erfurt and 6,115 cross-group observations inside segments, counting sites separately for each ordered pair.

The [omission checks](outputs/mismatch_checks.tsv) remove chromosomes via [chromosome totals](outputs/mismatch_chromosomes.tsv) or remove focal pairs while retaining the same pool of alternative partners at each site. This check covers the primary individuals and their subsets. The I14852 substitutions enter the segment and frequency comparisons separately. These overlapping observations cannot provide independent validation of the imputed tracts. Restricting observed alleles to transversions checks mismatch rates inside existing segments. Calling new segments using only transversions would require a separate calibration. [Ringbauer et al.](https://doi.org/10.1038/s41588-023-01582-w) measured the dependence of segment recovery on coverage.

## Conditional timing model

The [registered model](DESIGN.md) sums the contributions of many ages of common ancestors, following the shared-block reasoning of [Ralph and Coop](https://doi.org/10.1371/journal.pbio.1001555). A separation G generations before the older sample permits a common ancestor from generation G + 1 onward under isolation. At generation g, the break rate k per Morgan equals 2g plus the sampling gap and any extra breaks. On a chromosome of length L Morgans the expected number of surviving segments of length at least x is exp(−kx) × [1 + k(L − x)]. Every chromosome exceeds the largest cutoff. One Morgan equals 100 cM.

The common population has effective size N of 500, 2,000 or 8,000. Each pair of lineages still separate has probability 1/(2N) of coalescing in a generation there. Under contact, 5% or 20% of lineage pairs can also coalesce in generations 3 through G with per-generation probability 1/(2 × 951), using the earlier Erfurt effective size for illustration. All surviving pairs enter the common pool. These fractions specify access to a common pool of ancestors. They do not estimate a migration rate.

For each generation the model sums over chromosomes, weights by the probability of coalescence at that generation and multiplies by four for a diploid pair. Sums through 250 generations agree with 500 to relative tolerance 10⁻¹⁰. Subtracting successive cumulative expectations gives the counts for disjoint bins beginning at 8, 12, 16 and 20 cM. Partial detection retains 50%, 80%, 100% and 100% of the segments in those bins respectively. The [profiles](outputs/profiles.tsv) give expected counts across all 48 pairs in these individual bins before normalization. The [sharing table](outputs/sharing.tsv) gives cumulative counts at or above each cutoff.

The conditional likelihood uses multinomial probabilities over the retained bins. The [fits](outputs/history_fits.tsv) include deviance against a separate fitted probability per bin, the expected count at the preferred generation and every interval with twice the log likelihood loss at most 3.84. Some models give disjoint intervals. The sample checks repeat the reference fit at both length cutoffs. A chromosome omission removes both its segments and its map length. The reference model’s 8 cM deviance is 0.915.

At each of three ages in each of 72 scenarios, the simulation draws 2,000 sets of 70 independent segments and selects the most likely of the three ages under the fixed reference model. It uses NumPy’s default random generator with seed 314159. This tests sensitivity to incorrect assumptions under optimistic conditions. In the model with 5% contact and otherwise reference settings, only one of 2,000 trials at 25 generations received the correct age. Real pairs share people and ancestors, which can further reduce the information available.

## Reproduction

From this directory, Python 3.10 or later and NumPy suffice for the offline check. It checks upstream hashes, reconstructs the means and primary jackknife, recomputes the histories through a backward recurrence over 500 generations and replays the classifications. The tested numerical environment used NumPy 2.3.3. Matplotlib 3.10.6 produced the [figure](figures/sharing.pdf).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
```

The optional direct check reads the public Tàrrega call archive, the four marker arrays and the earlier Erfurt public subset. It computes differentiation from within-group and between-group allele mismatches and checks all segment boundaries. Use the files identified in the manifest.

```sh
python3 verify.py --direct --tarrega "$TARREGA" --grid "$GRID" --previous "$PUBLIC_115"
```

To rebuild from the public extracts, use the AADR annotation and 2M marker manifest, the Tàrrega supplement ZIP and Erfurt Data S2 workbook, and the public genotype archives from the earlier studies. The grid reader selects only chromosome, GRCh37 position, transversion flag and genetic position. Existing segment calls are read from the repository. For a separate workstation, stage the roster, input manifest, code and segment table, pass the copy with `--segments`, and return the eight compact genotype-analysis tables before running `sharing.py`.

```sh
python3 roster.py --anno "$ANNO" --tarrega "$SUPPLEMENT" --erfurt "$DATA_S2" --previous "$PUBLIC_115"
nice -n 15 python3 genotypes.py --ancient "$ERFURT" --tarrega "$TARREGA" --snp "$SNP" --grid "$GRID"
python3 sharing.py
python3 chronology.py
python3 decisions.py
python3 figure.py
python3 verify.py
```
