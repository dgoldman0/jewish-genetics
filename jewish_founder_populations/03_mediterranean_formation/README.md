# Can North African affinity be distinguished from the Mediterranean background?

The European comparison sample changed the estimated North African weight at every site. A new test with two historical populations held out of fitting recovered a known 10% addition in **0–1% of simulations**. That is far below the required 80%. The present test cannot determine how much ancestry came through a separate North African contribution, including whether that additional contribution was zero.

## How the European reference changes the answer

The [archived mixture models](outputs/archive.tsv) used Roman Lebanon and a Guanche reference. Replacing late antique Iberia with medieval Italy raised the fitted Guanche weight by about four to five percentage points across the four comparisons.

| Target | Iberian reference | Italian reference |
|---|---:|---:|
| Tàrrega Iberian trio | 8.2% | 12.8% |
| Tàrrega western trio | 7.1% | 11.8% |
| Erfurt core | 5.1% | 9.7% |
| Norwich, corrected calls | 2.6% | 6.6% |

The first three rows use the earlier strict qpAdm fits, which restrict markers to those shared in each fit. All six all-marker solutions were feasible with fit p values above 0.12. On transversions the Erfurt Italian model assigned a negative weight to Lebanon. The [corrected Norwich comparison](../../tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/README.md) also admitted a two-source model with Lebanon and Italy alone (p = 0.243 on all markers and 0.276 on transversions). A plausible fit leaves competing explanations open. The archive keeps the original variable-site estimates separate.

## Predicting similarity to two withheld groups

![Fitted modern Moroccan weights and recovery in the simulations](figures/comparison.png)

The [new comparison](TEST.md) used 107,825 shared markers, including 18,940 transversions, in the western quartet, the Iberian trio and the Erfurt core. We fit five allele-frequency contrasts using a contemporary Lebanese and Syrian sample, Spain, Sicily or Abruzzo, and optionally Morocco. We then predicted affinity to Guanche and Neolithic Moroccan samples relative to Basques. These coefficients answer a different question from the archived Guanche weights. They measure the ability of modern samples to predict the withheld contrasts.

The fitted Moroccan weights were 0–0.17% at Erfurt, 0–3.01% in the Iberian trio and 0–3.28% in the western quartet. The Abruzzo models improved both predictions on all markers in each group. The Spanish models gave zero weight to the added source throughout. No group met the [prediction and sensitivity criteria](outputs/decisions.tsv). The [detailed fits](outputs/predictions.tsv) include capture restrictions, the original western trio of ROQ4, ROQ5 and ROQ7, omissions of the related Iberian individuals and a mixed-assay historical comparison.

For each of the nine primary fits, 500 simulations at zero returned no false detections. At 10%, only five of the 500 Erfurt simulations with Spain passed, and none passed in the other eight settings. The [simulation](outputs/recovery.tsv) preserves the covariance of the seven observed contrasts within chromosomes by reversing residuals together. It tests a specified effect in that model. Improved discrimination would require more informative comparison groups or a more sensitive, independently calibrated statistic before estimating routes or dates.

## Verification

The [manifest](outputs/inputs.tsv) identifies the public sources. The [historical comparison roster](outputs/validation_roster.tsv) records dates, assays, quality assessments and available contamination measures. Release damage and mitochondrial estimates are missing for these six profiles. The primary test restricts both held-out populations to shotgun data. The [target roster](outputs/roster.tsv) retains release warnings and relatedness. The additional comparisons use transversions to assess sensitivity to damage.

Run `python3 measure.py` with the staged public inputs to verify marker identity, compare the Erfurt calls across extracts and compute [chromosome sums](outputs/products.tsv). Run `python3 analyze.py` for the fitted predictions, simulations and figure, then `python3 verify.py` to replay the numerical results and check recovery in noise-free mixtures.
