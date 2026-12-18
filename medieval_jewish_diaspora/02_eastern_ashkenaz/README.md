# Eastern European ancestry in medieval Erfurt

Among the people buried in Erfurt’s Jewish cemetery, eleven share more ancestry with eastern Europeans than the twelve in our comparison group. How much of that difference can we explain with medieval Polish genomes? One earlier model assigned 3% of the ancestry of the eleven to a Han Chinese reference. That estimate raised the possibility of a second contribution from farther east.

**The evidence for eastern European affinity holds up. The source of the remaining difference is unresolved.** When we compare Han with either of two African populations, the eleven still show excess affinity to Han after the Polish adjustment. When we compare Han with Karitiana, the difference is close to zero. Shared ancestry across a wider part of Eurasia, the choice of Polish reference or other differences between the two Erfurt groups could produce this pattern.

## What the published study found

[Waldman and colleagues](https://doi.org/10.1016/j.cell.2022.11.002) distinguished an eastern European–shifted group, Erfurt-EU, from a group closer to Mediterranean Jewish populations, Erfurt-ME. Their mixture analysis allowed 69% Erfurt-ME and 31% modern Russian ancestry for Erfurt-EU. Their formal tests found no support for an additional East Asian source. The [published supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0092867422013782-mmc1.pdf) reports a mean 2.7% East Asian component for Erfurt-EU in a descriptive clustering analysis with seven components. In the formal tests with Lebanese, modern Italian, Russian and Han sources, both Italian alternatives failed to fit Erfurt-EU (p = 7.5 × 10⁻⁸ for southern Italy and 1.8 × 10⁻⁴ for northern Italy).

The difference between that result and our earlier estimate concerns the populations and methods used to represent ancestry. The published Russian coefficient motivates the 31% sensitivity calculation below. It gives us no independent estimate of a Polish contribution to the eleven people in our sample. We also examine weights of 20% and 40%.

## The comparison within Erfurt

Erfurt’s Jewish cemetery served both the community destroyed in 1349 and the community reestablished in 1354. The dates of the sampled burials overlap these periods. The [registered analysis](../PLAN.md) retains the earlier core of twelve Erfurt-ME individuals and excludes I14852 from both groups. Across 830,485 shared autosomal sites, the eleven Erfurt-EU individuals show greater affinity to the Polish sample relative to Mbuti (Z = 8.58). Restricting the calculation to 151,500 transversions, which are less susceptible to ancient DNA deamination, gives Z = 5.04. The groups were originally distinguished in part by eastern European affinity, so this comparison checks that the expected difference is visible on the selected markers.

For each reference population R we calculated a residual from the allele frequencies at each site. A positive value means that the observed group difference favors Han over R more than the specified Polish comparison predicts.

```text
observed  = f₄(Erfurt-EU, Erfurt-ME, Han, R)
predicted = Polish weight × f₄(Poland, Erfurt-ME, Han, R)
residual  = observed − predicted
```

| Comparison at 31% Polish weight | All-site residual × 1,000 | Z, all sites | Transversion residual × 1,000 | Z, transversions |
|---|---:|---:|---:|---:|
| Han versus Mbuti | +0.508 | +6.21 | +0.451 | +3.20 |
| Han versus Yoruba | +0.510 | +6.62 | +0.432 | +3.30 |
| Han versus Karitiana | +0.047 | +0.67 | −0.019 | −0.16 |
| Han versus Papuan | +0.153 | +2.14 | +0.270 | +2.27 |

![Residual allele-frequency differences relative to the four comparison populations](figures/erfurt.png)

The first two comparisons produce similar estimates. They can reflect differences in ancestry shared by many populations outside Africa. The other comparisons ask whether the residual favors Han over two more closely related references. The Karitiana comparison misses both registered thresholds. The Papuan comparison clears the transversion threshold of Z ≥ 2 and falls short of Z ≥ 3 on the full set. The reference groups serve as comparisons only. The data do not identify a particular ancestral people, a direction of travel or a discrete admixture event.

### Families, sequencing and the Polish sample

We repeated the analysis with one member of each of two Erfurt families. I14904 and I13869 were father and daughter. I14850 and I14853 were mother and son. Across all four ways of retaining one member of each pair, the Han–Mbuti residual at 31% Polish weight gives Z = 5.39–5.91 on all sites and 2.81–3.30 on transversions. Its sign also survives every single-person omission and both alternative weights.

Waldman and colleagues identify one woman in this group, I14740, with a mitochondrial lineage (N9a3a1b1) on a Central or East Asian branch. That observation concerns one maternal line. When we leave I14740 out, the autosomal Han–Mbuti residual persists (Z = 6.34 and 3.46) and the Han–Karitiana contrast remains weak (Z = 1.11 and 0.22).

Twenty Erfurt profiles use the 1240k capture assay. Three combine 1240k with Twist capture. Removing these three gives Z = 6.65 and 3.91. Independently, substituting shotgun sequences for the capture profiles of I14738, I14740 and I14847 gives Z = 6.25 and 2.89. A [paired comparison](outputs/assay_pairs.tsv) restricted to people called by both assays at each site has a maximum absolute Z of 1.58. This check covers three Erfurt individuals. It leaves potential systematic differences between the Polish shotgun genomes and Erfurt capture data open.

The [original Polish study](https://doi.org/10.1186/s13059-023-03013-9) dates Santok burial 164 to 1028–1184 CE by radiocarbon analysis. The [roster](outputs/roster.tsv) retains both that date and the conflicting BCE label from the Allen Ancient DNA Resource (AADR). All 30 Polish individuals have a passing AADR assessment. Restricting the panel to the 17 with a reported male or female genetic sex and mitochondrial contamination of at most 5% gives Han–Mbuti Z = 6.17 and 3.07. Mitochondrial contamination is a separate measurement from nuclear contamination.

## How much does the earlier 3% estimate tell us?

We paired [360 archived qpAdm fits](outputs/model_pairs.tsv) across all sites and transversions. The program tests whether reference populations can account for the target’s relationships to a set of comparison groups. A fit counted here requires feasible weights and p ≥ 0.05 on each marker set.

| Target | Designs with Han passing both | Designs without Han passing both |
|---|---:|---:|
| Erfurt-EU, 11 people | 1 of 10 | 0 of 43 |
| Erfurt-ME core, 12 people | 0 of 10 | 1 of 43 |
| Three Erfurt-EU people, capture | 0 of 6 | 0 of 31 |
| The same three people, shotgun | 0 of 6 | 0 of 31 |

The one successful Erfurt-EU fit used Roman Lebanon, medieval Italy, medieval Poland and Han. Its Han weight was 3.0% ± 0.6 percentage points on all markers (p = 0.057) and 3.6% ± 1.1 on transversions (p = 0.335). Requiring common markers across the earlier model panel lowered the full-set fit to p = 0.023. The transversion fit then assigned a negative weight to Lebanon. The three-source version with Han moved to the comparison set gave p = 5.89 × 10⁻¹⁰ and 0.0086. Moving Han changes the reference set from 15 to 16 populations. These fit probabilities cannot measure the incremental evidence for a fourth source under identical conditions. The 53 designs also share data and assumptions.

The earlier [DATES calculations](outputs/conditional_dates.tsv) placed the central estimates at 612 CE with Han and French references and 678 CE with Han and Erfurt-ME. Their respective 95% intervals span 123–1100 CE and 118–1237 CE. Both the choice of reference and the wide intervals limit the historical inference. **A seventh-century East Asian migration remains unestablished.** The Erfurt sample alone cannot establish how all later eastern Ashkenazi communities formed.

## Methods and reproduction

Each observation uses the difference between the first two allele frequencies multiplied by the difference between the last two. We used the same sites across all 31 sample selections. This requires at least one call per group after every omission, substitution and restriction. We calculated uncertainty on the difference itself, preserving the covariance of its two terms. The jackknife deletes chromosome-specific 5 cM blocks weighted by their site counts. There are 714 occupied blocks on the full set and 713 on transversions. These errors condition on the references and choice of weight. They omit uncertainty in the historical model.

The [manifest](outputs/inputs.tsv) identifies the public sources and checksums, including the 115 selected genotype rows in roster order. The [roster](outputs/roster.tsv) records the source dates, assays, damage, contamination metrics where available and quality flags. Ancient rows require a passing assessment. The modern diploid reference rows retain the AADR provisional pass label. The [decision table](outputs/decisions.tsv), [site-matched contrasts](outputs/affinities.tsv), [Polish control](outputs/polish_control.tsv) and [5 cM block sums](outputs/primary_blocks.tsv) cover the registered tests.

Run `python verify.py` in this directory for the offline checks using the Python standard library. They reconstruct the primary estimates and their errors from the block sums and compare the archived fits against the source rows. To recompute the study, use NumPy, pandas, SciPy and Matplotlib. Supply the [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) public 2M individual-major TGENO, SNP and individual files, the 1240k annotation file and [Stolarek et al., supplementary file 2](https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-023-03013-9/MediaObjects/13059_2023_3013_MOESM2_ESM.xlsx). The genotype file must be uncompressed for indexed reads.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python prepare.py --snp "$SNP" --ind "$IND" --anno "$ANNO" --tgeno "$TGENO" --poland "$XLSX"
python analyze.py
python figure.py
python verify.py --direct
```

The recorded run used the equivalent public rows from the [existing subset](../../medieval_tsarfat/02_diaspora_ibd_and_european_source/stage3a_extract_aadr_europe.py) and the `--public-ancient` option for the three shotgun profiles. It checked every Erfurt capture call and the marker order against a second public extract. The optional direct check recalculates the common marker mask and all eight primary residuals from the genotype rows. No new qpAdm or DATES fits enter the comparison.
