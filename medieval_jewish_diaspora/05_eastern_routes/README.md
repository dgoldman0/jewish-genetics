# Can medieval Europeans account for the eastern affinity at Erfurt?

**Yes, within the resolution of these comparisons.** The difference between two groups buried at Erfurt fits a mixture using medieval samples from Poland and Shekshovo, in the Volga–Oka region. The [earlier analysis](../03_eastern_affinity/README.md) had shown that a present-day Russian reference could absorb most of the signal. We can now make the case with European burials whose reported date ranges end before 1250 CE.

This matters because a comparison with medieval Poland alone suggested a separate eastern contribution. The Polish sample represents only part of the variation available in eastern Europe at the time. A second model that adds an ancient northern Chinese reference to the Polish sample also fits. **The data leave both histories open.** Neither model identifies a particular migration, a Jewish intermediary or the geographic origin of any individual at Erfurt.

![Fixed Jinan weights from zero to three percent meet the criteria on both marker sets. Simulations show limited ability to distinguish the models.](figures/routes.png)

[Vector figure](figures/routes.pdf) · [Registered tests](DESIGN.md) · [Methods and reproduction](METHODS.md)

## What the two explanations predict

We compared the 11 people with greater eastern European affinity at Erfurt with the twelve-person core, following the grouping in [Waldman et al.](https://doi.org/10.1016/j.cell.2022.11.002) and the earlier exclusion of I14852. The core supplies a common reference. The test addresses ancestry that differs between these two groups. A contribution shared equally by both groups would disappear in this comparison.

Both models had to account for five western Eurasian contrasts and the broad excess of sharing with Han relative to Mbuti. We then measured how well each model predicted seven further comparisons of allele sharing with other populations relative to Han. A smaller root mean square error means closer predictions.

| Additional references alongside the Erfurt core | Prediction error per million, all markers | Prediction error per million, transversions | Meets the residual limits on both sets |
|---|---:|---:|---|
| Medieval Poland alone | 238.0 | 238.7 | No |
| Medieval Poland and Shekshovo | 52.1 | 47.8 | Yes |
| Medieval Poland and Jinan | 135.5 | 87.6 | Yes |

The [main comparison](outputs/fits.tsv) used 731,306 markers, including 134,535 transversions, which are less sensitive to ancient cytosine damage. The European model's advantage came to 2.43 standard errors on all markers and 0.34 on transversions. The registered thresholds were three and two. Fitting odd chromosomes and predicting even chromosomes favored the European model. Reversing the chromosome sets favored the Jinan model. Both reversals appear in the [paired results](outputs/paired.tsv).

All seven evaluation contrasts include Han. In an [exploratory check](CENTERING.md), a common offset explained 70% of the Jinan model's mean squared prediction error on all markers. After we subtracted that offset from the seven residuals in each model, the European advantage fell to [1.17 standard errors](outputs/centered.tsv) on all markers and 0.12 on transversions. The geographic differences among the seven populations carry less evidence for a preference than the original errors suggest.

## How much room remains for an additional contribution?

We allowed both Shekshovo and Jinan in the same model. For each fixed Jinan weight we estimated the other weights again. Every tested weight from zero through 3% in steps of 0.25 percentage points met the limits on both marker sets. At 3.25%, the Hazara–Han prediction missed by 3.09 standard errors on all markers. The [grid](outputs/profile.tsv) describes compatibility with these references and criteria. It supplies no population-wide upper bound on ancestry from eastern Eurasia.

When we removed Shekshovo and estimated the Jinan weight freely, the estimate reached 4.18% on all markers. The largest geographic discrepancy was 2.985 standard errors, close to the cutoff. Estimating the weight again in each block deletion allows its uncertainty into the error calculation. The grid holds that weight fixed. The two calculations answer different questions.

The European model met the residual limits in all tested variations. The size of its advantage varied. The Jinan model missed a geographic check on the restricted Erfurt capture panel. The direction of the error difference changed in some [source and sample checks](outputs/paired.tsv). These comparisons give no compelling reason to assign a separate eastern contribution.

## How often would the test recognize the true model?

We generated a 3% Jinan contribution and a European alternative chosen to resemble it on the six fitting contrasts. We used different people from Shekshovo and Jinan to generate and classify the examples. The [simulation results](outputs/recovery.tsv) below give the number correctly classified per 10,000 trials. Ties count as unresolved.

| Generating model | All markers | Transversions |
|---|---:|---:|
| European alternative | 8,502 | 5,718 |
| Additional 3% from Jinan | 6,992 | 5,238 |

The registered target was 8,000 correct classifications in each cell. Splitting the references reduced coverage to 290,908 positions and 57,825 transversions. The experiment measures resolution under that coverage and noise model. Even this simplified choice between two known populations proved difficult. The [decision record](outputs/decisions.tsv) therefore supports neither route over the other. The result changes what requires explanation at Erfurt. Medieval European regional variation can account for the difference that initially motivated a search for a separate eastern source.
