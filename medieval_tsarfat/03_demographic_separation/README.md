# Recent relatedness in Erfurt and the western group at Tàrrega

Pairs within the twelve-person Erfurt core shared about four times as much DNA in long segments, on average, as pairs linking Erfurt to the four people in the western group at Tàrrega. The excess persisted under every sample restriction. It supports more recent common ancestry within this Erfurt group. **The genomes leave the date of any separation between Tsarfat and Ashkenaz open.** The proposed sequence of a shared founder event followed by a second bottleneck remains one possible history.

The two groups serve as indirect evidence for different medieval Jewish communities. The [earlier Norwich comparison](../../tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/README.md) motivates the connection between the western group and *Tsarfat*, the Jewish communities of northern France. ROQ1, ROQ4, ROQ5 and ROQ7 were buried in mass grave 164 at Tàrrega in July 1348. The Erfurt core consists of twelve people in the subgroup that [Waldman and colleagues](https://doi.org/10.1016/j.cell.2022.11.002) called Erfurt-ME. This group in Thuringia serves as a proxy for Rhineland Ashkenaz. The study includes no burials from northern France or the Rhineland itself.

The main autosomal analysis includes ROQ7 and excludes his [close relative I14852](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md), a woman buried individually in grave 41 in Erfurt’s Jewish cemetery. Two checks substitute her for ROQ7 in the western group, once for each of her laboratory profiles. The older Norwich burials contribute historical context only.

## Recent common ancestry

The [archived calls](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv) identify stretches of DNA that two people likely inherited from a common ancestor. Each [pair mean](outputs/sharing.tsv) includes pairs with no detected segment. Lengths are in centimorgans (cM).

| Pairs | Number of pairs | Segments ≥8 cM | Mean cM per pair at ≥8 cM | Segments ≥12 cM | Mean cM per pair at ≥12 cM |
|---|---:|---:|---:|---:|---:|
| Within the Erfurt core | 66 | 356 | 65.74 | 133 | 33.03 |
| Between the two groups | 48 | 70 | 15.76 | 18 | 5.65 |
| Within the western group | 6 | 4 | 8.67 | 2 | 5.56 |

Across the sensitivity checks, the smallest within-Erfurt excess over cross-group pairs was 38.78 cM per pair at the 8 cM threshold and 17.86 cM per pair at 12 cM. The checks included removing each person or chromosome in turn, pruning relatives, dropping mixed capture profiles and restricting the sample to people with at least 300,000 observed sites on the 1240k panel. That last restriction left two western and seven Erfurt individuals. The six pairs within the full western quartet provide little precision about sharing within Tsarfat.

![The Erfurt excess persists across eight sample selections. The preferred time of separation under isolation varies from 8 to 19 generations in those selections.](figures/sharing.png)

[Vector figure](figures/sharing.pdf) · [Sample definitions](outputs/selections.tsv) · [Timing results by sample](outputs/sensitivity.tsv)

Two features of the original data help interpret the contrast.

- **Observed alleles inside the segments.** At transversion sites, which are less sensitive to ancient DNA damage, each focal person’s allele matched the partner’s allele more often than it matched those of other Erfurt individuals at the same positions. After subtracting the difference outside the segments, the mismatch rate was lower by 3.76 percentage points within Erfurt and 2.64 points across groups. The [check](outputs/mismatch_checks.tsv) uses unimputed calls from the same individuals and overlapping data. It supports aggregate sharing and leaves the rate of missed segments unknown.
- **Homozygosity within each person.** When both parents transmit the same stretch of DNA from a common ancestor, their child can carry a long run of matching alleles. [Runs from 4 up to 20 cM](outputs/runs.tsv) averaged 42.32 cM per person in Erfurt and 19.27 cM in the western quartet. Removing the three Erfurt individuals with at least one run of 20 cM or longer left an average of 39.44 cM. The direction persisted in both the 4–8 and 8–20 cM intervals. The original run calls use all markers together.

These observations fit the [earlier estimates](../01_integrated_tsarfat_profile/outputs/tsarfat_haproh_ne.tsv) of a smaller effective population in Erfurt. Family sampling, local marriage patterns and differences in segment detection can also affect the comparison. The observations come from many of the same individuals and loci.

## Allele-frequency evidence

The [first study](../01_integrated_tsarfat_profile/outputs/tsarfat_af_divergence_fst.tsv) restricted its direct comparison to markers also present on a modern array. Its estimate of differentiation on 17,003 transversions was −0.00215. Using the full ancient marker set increased the number of usable transversions sevenfold. The new [Hudson estimates](outputs/frequencies.tsv) use one observed allele per person per site, before imputation.

| Markers | Eligible sites | Differentiation, F<sub>ST</sub> | Standard error | Estimate in standard errors | Registered minimum |
|---|---:|---:|---:|---:|---:|
| All | 652,970 | 0.00903 | 0.00128 | 7.04 | 3 |
| Transversions | 119,857 | 0.00401 | 0.00241 | 1.66 | 2 |

Every sample and assay choice on the expanded grid gave positive estimates on both marker sets. The primary transversion estimate fell short of the [registered criterion](DESIGN.md). Its magnitude also falls within the range seen when the Erfurt core alone is divided into two groups of six. Of the [462 distinct divisions](outputs/within_splits.tsv), 50 gave a larger estimate. Those divisions share individuals and differ in size from the primary comparison. They provide a scale for internal variation.

Removing ROQ4 reduced the transversion estimate to 0.00068. Substituting I14852 for ROQ7 raised the estimate to 2.32 standard errors with her combined profile and 2.11 with her original capture profile. Her two profiles overlap. On the 109,039 transversions common to all four assay comparisons of the primary groups, the estimates ranged from 1.12 to 1.55 standard errors. The primary result governs the inference.

## What the lengths can date

ROQ7 contributed **37 of the 70** cross-group segments, including the only one longer than 20 cM. He shared that 25.28 cM segment on chromosome 3 with I13870 from Erfurt. Of the remaining 69 segments, 52 were 8 to under 12 cM long, 12 were 12 to under 16 cM and five were 16 to under 20 cM. Long segments usually come from more recent ancestors. An older separation followed by occasional contact can also produce recent ancestors. The [earlier estimate of 17.6 generations](../../tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/outputs/ibd_divergence_timing.tsv) summarized the ages of common ancestors for the original western trio’s 59 segments. A population can separate long after those ancestors lived.

The reference model assumes complete isolation, an ancestral effective size of 2,000, contemporaneous samples and perfect segment detection. With the number of segments held fixed, it fits best at ten generations before the older sample. The descriptive support range runs from six to fourteen generations. Raising the cutoff to 12 cM leaves eighteen segments and widens that range to four through twenty generations. Omitting ROQ7 moves the preferred time to fourteen generations at the original cutoff. Substituting I14852 moves it to seventeen or nineteen, depending on the profile.

The [model predictions](outputs/profiles.tsv) show why even an accurate segment count can leave the timing ambiguous. Under isolation, each additional generation adds two expected recombination breaks per Morgan across the two lineages. A separation five generations before sampling with ten extra breaks per Morgan in the inferred segments gives the same predictions as a separation ten generations before sampling with no extra breaks. Both models predict **64.04 segments** across the 48 pairs, with identical expectations in every length interval. This example uses an assumed break rate. The actual rate in these pairs is unknown.

| Model for the primary sample | Preferred generations before the older sample | Descriptive support | Expected segments at that fit |
|---|---:|---:|---:|
| Reference isolation | 10 | 6–14 | 64.04 |
| Isolation with ten extra breaks per Morgan | 5 | 1–9 | 64.04 |
| Contact possible for 5% of lineages | 11 | 6–26 | 64.56 |
| Same contact, ancestral size 500, reduced recovery of shorter segments | 16 | 11–28 | 79.53 |

The [fits](outputs/history_fits.tsv) use relative frequencies in the length intervals. The last column checks the implied total against 70 observed segments. For example, the first contact model includes 25 generations in its conditional range, yet at that age predicts only 22.61 segments. The ranges describe the fit within each model. They carry no calibrated confidence level.

In [simulations](outputs/recovery.tsv) under the reference assumptions, the procedure correctly distinguished 5, 15 and 25 generations in 97.80%, 87.85% and 90.15% of trials respectively. When the generating assumptions varied, only **10 of 72 scenarios** reached 80% accuracy at all three ages. The preferred age class changed with the sample and cutoff. The outer limits of the conditional ranges reached both ends of the 0–50 generation grid. The [registered tests](outputs/decisions.tsv) therefore support the excess of recent sharing within Erfurt and leave the timing, extent of contact and sequence of founder events unresolved.

See [Methods and reproduction](METHODS.md) for the date and assay checks, model, simulations and offline verification.
