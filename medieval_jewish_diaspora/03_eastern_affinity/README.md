# How the European reference changes the evidence from Erfurt

The two groups buried in medieval Erfurt differed in how much ancestry they shared with eastern Europeans. **Two European samples that fit our western comparisons predict quite different levels of sharing with populations farther east.** This limits the historical meaning of the additional component in the [earlier Erfurt analysis](../02_eastern_ashkenaz/README.md).

In an exploratory comparison on identical markers, a model using medieval Poland assigned 2.96% to an additional reference from northern China. Substituting present-day people from Vologda in northern Russia reduced that weight to 0.41%. Ancestry already present in eastern Europe could therefore account for much of the difference. The available genomes leave the actual source population, the route of transmission and the date open.

## What the two groups in Erfurt tell us

[Waldman and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC9793425/) modeled the Erfurt group with more eastern European ancestry (Erfurt-EU) as 69% of the other group (Erfurt-ME) and 31% modern Russians. They found little support for a distinct East Asian contribution. Our previous comparison held the weight at 31% and substituted medieval Poles. That left an excess of allele sharing with Han relative to Mbuti.

We compared 11 people from Erfurt-EU with 12 from the Erfurt-ME core. For each European sample we first estimated the weight from five western Eurasian comparisons, then checked the prediction against three other populations. Seven of eight samples passed those checks. The eight people from two early medieval sites in Ukraine gave a poor fit. The result applies to those burials. The [paired errors](outputs/paired_errors.tsv) identify no single best European reference.

![Estimates of the European weight and two residual comparisons for eight European samples](figures/europe.png)

The middle panel shows the difference between observed and predicted sharing with Han relative to Mbuti. A positive value can reflect ancestry shared across much of Eurasia. The right panel asks how much of the difference remains when Karitiana replace Mbuti. **None of the eight models met the joint criterion for greater sharing with Han relative to both Karitiana and Papuan.** The [family and sequencing checks](outputs/europe.tsv) repeat the comparison after retaining one person from each of two close families, restricting the capture assay and substituting three shotgun genomes. Transversions are a subset of markers less sensitive to common ancient DNA damage.

The earlier Polish result is reproducible. Its Han–Mbuti difference was 6.21 standard errors above zero on all markers and 3.20 on transversions. The earlier study required a call after every individual omission. The new comparison matches sites across its own family and assay checks. At a fixed 31%, that change moves the transversion statistic from 3.20 to 2.26. Estimating the weight and its uncertainty brings it to 1.93. The corresponding full-set statistic is 5.91. The [reconstruction](outputs/benchmark.tsv) separates the effects of the marker set and the fitted weight.

### Which part of eastern Europe?

The six medieval people from Gnezdovo in the Smolensk region give a result close to the Polish comparison. Eight people from Shekshovo in the Ivanovo region predict more eastern sharing than we observe at Erfurt. [Peltola and colleagues](https://doi.org/10.1016/j.cub.2022.11.036) document changes in ancestry in the Volga–Oka region during the medieval period. Two Shekshovo date intervals extend into the fourteenth century. In an [exploratory restriction](outputs/exploratory_dates.tsv) to the six earlier burials, the broad excess stays near zero and the western validation fails on both marker sets. Even the eight-person sample misses one western check on these restricted sites. The Czech comparison remains similar after removing the burial dated to 500–1700 CE. Estonia contributes only three people.

All 20 modern Russian genomes in our comparison come from Vologda. At their fitted weights, the Vologda and Polish samples both pass the western checks on 988,334 shared markers and on the subset of 179,940 transversions. To isolate the effect of choosing a different sample, we then held each weight at 31%. Substituting Vologda for Poland reduces the Han–Mbuti residual from 0.505 to 0.188 per thousand on the full set and from 0.297 to 0.026 per thousand on transversions. This [paired calculation](outputs/exploratory_donor_changes.tsv) uses Vologda as a present-day comparison. The medieval place of origin remains uncertain.

## How precisely can we locate the remaining affinity?

With Poland as the European reference, adding any of five ancient populations improved the prediction of eight eastern comparisons. The largest improvement came from western Siberia on all markers and from Kazakhstan on transversions. The [geographic fits](outputs/geography.tsv) use 192,460 sites, including 37,131 transversions, shared across two nonoverlapping subsets of each proxy population. Several populations can account for a similar pattern of allele sharing.

![Detection and correct geographic classification of simulated three-percent contributions](figures/recovery.png)

For a simulated 3% contribution from Jinan in northern China, the procedure detected a change in 99.99% of trials on all markers and assigned 76.62% of trials to the correct region. On transversions those figures were 89.45% and 47.85%. **No region achieved 80% correct assignment on both marker sets at any tested contribution from 1% through 5%.** The [simulations](outputs/recovery.tsv) use different people to generate and classify each contribution. They measure resolution under the fitted model and its estimated noise.

We then repeated the geographic comparison with each alternative European reference on sites shared with Poland. This [exploratory check](outputs/exploratory_geography.tsv) shows how the fitted weight for Jinan changes.

| Matched markers | Medieval Poland | Modern Vologda | Paired decrease ± one standard error |
|---|---:|---:|---:|
| All 192,458 | 2.96% | 0.41% | 2.55 ± 0.31 percentage points |
| 37,131 transversions | 2.62% | 0.55% | 2.07 ± 0.61 percentage points |

With Vologda, none of the five additions exceeded the simulated threshold on either set. The paired errors condition on the reference samples and the estimated covariance used to compare the models. Jinan represents a geographic sample with broad and varied dates. These weights come from the present allele-sharing comparisons. The [previous 3% estimate](../02_eastern_ashkenaz/README.md) came from a different model using Han, Roman Lebanon, medieval Italy and medieval Poland. Agreement in magnitude under one choice of European background supplies little information about a specific migration.

## Did other Jewish communities share the affinity?

An equal contribution to both Erfurt groups would disappear in the comparison between them. We therefore fitted each group separately against two sets of external references and did the same for Norwich and the western and Iberian groups buried at Tàrrega in July 1348. Across the five groups, none showed the required combination of specific contrasts under both backgrounds. At Erfurt-EU the broad Han–Mbuti statistic itself moved from 4.92 to 0.32 standard errors on the full marker set when we changed backgrounds. Some non-Jewish controls also produced large individual contrasts. The [external comparisons](outputs/communities.tsv) show why one contrast alone carries little weight here.

The joint comparison with 12 modern Jewish groups retained 18,069 transversions, below the registered minimum of 20,000. A separate modern comparison retained 20,738. Several groups fit at least one background poorly. [Direct comparisons](outputs/neighbours.tsv) on 26,150 transversions provided no consistent excess on both specific contrasts for Jews from Georgia, Azerbaijan or Uzbekistan relative to their neighbours. The Uzbek Jewish sample comprises two people. Nine eastern and nine western Ashkenazim also gave no clear difference. These comparisons leave an earlier shared contribution and an eastern Jewish connection unresolved.

## Individuals, families and chromosome segments

Across both Erfurt groups, greater eastern European affinity on one set of chromosomes predicted greater Han sharing relative to Papuan on the other. After retaining one member of each close family, the mean correlation ranged from 0.33 to 0.35 on all markers and from 0.44 to 0.54 on transversions. Each of the four family selections met the nominal permutation criterion. The association weakened within Erfurt-EU alone, with nine people per selection and all eight permutation probabilities above 0.24. The Karitiana comparison also failed to reproduce the pattern. The [individual tests](outputs/inheritance.tsv) are consistent with a difference between groups. They leave transmission within families open.

The chromosome search had too little power to resolve that question. We examined 21,927 intervals across 32 medieval people and 17,885 intervals across 108 modern Jewish participants. Each interval covered five centimorgans. When we simulated a contribution from a held-out Han genome across a whole interval on one chromosome copy, the screen recovered only 6 of 87,708 substitutions at medieval coverage and 323 of 71,540 on the modern array. Two modern windows exceeded the initial threshold. That procedure repeatedly drew the same extreme controls. Neither peak survived a conservative correction across people or repeated at the same position with alternative references. One different medieval window exceeded the alternative screen alone. **The search establishes no localized ancestry tract. Its low sensitivity leaves considerable room for missed segments.** The [calibration audit](CALIBRATION.md) explains the limits of the available controls.

## Evidence and reproduction

The [registered design](DESIGN.md), [window specification](WINDOWS.md) and [methods and reproduction guide](METHODS.md) give the sample definitions, decision rules and checks. The [input manifest](outputs/inputs.tsv) identifies the public data. The archaeological limits on dating the [Erfurt cemetery](../../tarrega_erfurt_kinship/06_historical_archival_cross_check/README.md) remain in force. The study concerns autosomal allele sharing. It supplies no direct medieval northern French genomes or documentary evidence of migration.
