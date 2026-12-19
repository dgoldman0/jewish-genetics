# Predicting reserved comparisons

## Public samples and measured inputs

This study reuses the [previous public measurement](../08_italian_ashkenazi_dates/METHODS.md) and its calibration, with the same 10 Italian Jewish, 18 Ashkenazi and 12 medieval Erfurt participants. The [manifest](outputs/inputs.tsv) identifies the tables and model code by SHA-256. The Behar and Erfurt groups are the ones described by [Behar et al.](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf) and [Waldman et al.](https://doi.org/10.1016/j.cell.2022.11.002). The model places the Erfurt subgroup on the branch ancestral to the modern Ashkenazi sample. Population structure within that branch, contributions from other communities and different histories for the two samples can affect every prediction.

The archived [burial table](../08_italian_ashkenazi_dates/outputs/burials.tsv) records dates, damage, contamination measures, relatives and capture assay from AADR v66.p1. Ten people have 1240k capture and two have additional Twist capture. The data use GRCh37 positions and a genotype probability threshold of 0.90 for imputed calls. The common modeled date varies over the intersection of recorded ranges, 1301–1389 CE. The assumption of contemporaneous sampling understates age uncertainty. Earlier [direct observations](../08_italian_ashkenazi_dates/outputs/agreement.tsv) favored the matched participant on transversions in both medieval–modern comparisons. The [calibration](../08_italian_ashkenazi_dates/outputs/quality.tsv) recovered 68.4% of ten-centimorgan implants within Erfurt against a 70% requirement. The model carries the measured detection rates through the analysis. Residual assay and imputation errors remain possible.

The primary analysis uses the pooled calls at eight centimorgans or longer passing the original extra-marker criterion. Table abbreviations I, A and E denote Italian Jewish, Ashkenazi and Erfurt respectively. A pair of letters identifies the populations compared. The original sample was already known when the [design](DESIGN.md) was specified. The partition withholds outcomes from numerical calibration within that sample.

## Background selection

The prior follows the [short-contraction model](../08_italian_ashkenazi_dates/METHODS.md). A contraction lasts one to six generations, with its recent edge 24–29 generations before 2000 CE. The two branches have separate effective sizes for the contraction, subsequent growth and the period before the contraction. Generation length varies between 25 and 30 years. A common reference split at 70 generations prevents the calibration procedure from choosing among the tested separation periods.

For each of 12,000 draws, simulate one panel on the odd autosomes. For each of the four control comparisons summarize counts from 8 to below 12 and from 12 centimorgans upward, pairs with a match and the largest individual number of matches. Apply the logarithm of one plus the count and divide each coordinate by its prior simulation standard deviation with a floor of 0.1. Keep the 600 smallest Euclidean distances and randomly assign equal numbers to training and testing. The [checksum](outputs/lock.tsv) fixes the parameter table before simulating the reserved outcomes. Equal weighting approximates conditioning on these measurements. It retains noise in each calibration panel.

[Selection shifted](outputs/parameters.tsv) the median effective size during the Ashkenazi contraction from 313 to 514 and the median coefficient of individual variation from 0.48 to 0.27. The selected central 95% range for the contraction size extended from 145 to 965. These are simulation settings conditional on a reference history. Larger effective size and weaker individual concentration can both reduce some discrepancies. The control check on even chromosomes uses fresh individual and pair effects for the same sample sizes. It tests the distribution of features across comparable panels without predicting which particular people will match again.

## Transfers, segment lengths and candidate histories

The three isolation histories sample a separation year uniformly in 200–500, 500–900 or 900–1200 CE. The contact histories use the earliest separation range. Moving backwards in time, a pulse switches each eligible lineage independently to the other branch. Each event has a direction drawn with equal probability. Medieval pulses use a uniform transfer fraction of 5–35% in 900–1200 CE. Later pulses use 0.5–15% in 1450–1750 CE. The two-event history draws both pulses independently. The fractions describe lineage transitions in these models. They cannot be read as population ancestry estimates.

The computation tracks four ordered states for the branches occupied by two lineages. A medieval lineage enters at its sampling date, after the recent pulse when moving backwards. At each generation, first apply any pulse to the active lineages. Before the split, two lineages together on a branch have coalescence probability one divided by twice its effective size that generation. At the split, combine surviving states and use the ancestral size. A pair can coalesce only before the older sample lived. The calculation ends at generation 300.

We apply the [previous length response](../08_italian_ashkenazi_dates/model.py) to the distribution of coalescence times with branch lengths reduced for sample age. The finite-chromosome term and measured detection matrix are evaluated separately for the 11 odd autosomes, the ten reserved even autosomes and chromosome 4. The three responses sum to the original full-genome response. Independent gamma multipliers for individuals and pairs induce correlated counts where people recur. The same multipliers apply to the simulated 21-autosome measurements and the extra chromosome 4 counts. Poisson draws conditional on those multipliers allow multiple matches per pair. This approximation omits explicit multi-person inheritance of one ancestral stretch and correlations among overlapping calls at the same locus.

## Recovery, fit and influence

Each of 300 training backgrounds supports eight fresh realizations per history, and each of the 300 other backgrounds supports six test realizations. Transfer settings and branch separation times are redrawn. The resulting 14,400 training and 10,800 test panels share no calibration draw across partitions. Repeated test panels within a background share parameters. The [reported standard error](outputs/recovery.tsv) uses the 300 background-level mean accuracies as its units.

We trained random forests of 128 trees with a minimum leaf size of ten and the square root rule for candidate features. Each cross-group comparison contributes counts in intervals beginning at 8, 10, 12, 16 and 20 centimorgans, the number of occupied pairs, the number of people with matches and the largest number of matches per person. We transform counts by the logarithm of one plus the count. A sensitivity analysis combines the last three length intervals into one. Pairwise choices restrict the same six-class forest scores to the named alternatives. Shuffling test labels gives 16.5% recovery in the primary cross-group analysis.

For each comparison block, scale transformed features by the standard deviations over the training simulations with a floor of 0.1. Compute the distance to the tenth nearest training example within each history. The 95th percentile of test distances within that history sets its compatibility threshold. [Marginal intervals](outputs/forecast.tsv) are empirical quantiles. For the ten even controls the two-contact model had 59 occupied Erfurt pairs against a central 95% range of about 30–58. The joint distance still passed. In the full panel only [14 of 1,800 late-isolation simulations](outputs/extremes.tsv) reached both observed counts and included a segment of at least 20 centimorgans in each cross-group comparison. The other histories yielded zero such panels. This conjunction does not require both long segments to fall on chromosome 4.

The [influence checks](INFLUENCE.md) keep model settings fixed. Restoring chromosome 4 in one comparison uses the corresponding simulated counts in both training and testing. Deleting one segment from the observations alone retains the original full-genome thresholds. The interval count merges all calls overlapping by at least one base pair within a chromosome and comparison, including chains. The primary 12 Italian Jewish–Erfurt matches on chromosome 4 have 297 transversion observations and a mean agreement advantage of 9.30 percentage points. These observations can repeat positions across pairs. Under regularized frequencies, eight matches remain in four connected intervals.

## Reproduction

Run these commands in this directory with the archived tables and software described in the [previous study](../08_italian_ashkenazi_dates/METHODS.md). The simulation programs used Python 3.11, NumPy 2.4.6, SciPy 1.17.1 and scikit-learn 1.7.2. The compact verifier needs NumPy. The figure uses Matplotlib.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B freeze.py
python3 -B forecast.py
python3 -B recovery.py
python3 -B predict.py
python3 -B influence.py
python3 -B analyze.py
python3 -B verify.py
~~~

The five workstation calculations took about 13 seconds together. A second calculation reproduced the saved simulation tables byte for byte. The verifier checks the frozen checksum, measured feature counts, date and assay records, the sum of chromosome responses, the equivalence of the single-event calculations with the previous model, the null second-event limits, and the final decisions. Retraining the classifiers requires the full sequence.
