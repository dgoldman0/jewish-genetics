# When did Italian Jews and Ashkenazim share common ancestry?

**The observed sharing is difficult to explain by separation in 200–500 CE followed by complete isolation. The data leave open whether common ancestry persisted into the Middle Ages or contact resumed after an earlier separation.** None of the four histories tested fits the whole sample well enough to assign a date.

The distinction matters for interpreting medieval Erfurt. A person buried there can share ancestry with both modern communities even if they had already separated. Comparing the amount of sharing between groups with the amount within each group helps evaluate that possibility.

## How widespread is the connection?

We applied one search to ten Italian Jewish participants, eighteen Ashkenazi participants and twelve people buried at Erfurt. The [780 pairs](outputs/pairs.tsv) include those with no detected match. The 56 matches between the two modern communities reproduce the [earlier comparison](../../medieval_jewish_diaspora/06_italian_ashkenazi/README.md) and involve eight Italian Jewish and seventeen Ashkenazi participants. A person can contribute to multiple pairs and a pair can share several segments.

| Comparison | Pairs with a match | Segments of at least 8 centimorgans | Reaching 12 centimorgans |
|---|---:|---:|---:|
| Italian Jewish–Ashkenazi | 45 of 180 | 56 | 6 |
| Italian Jewish–Erfurt | 40 of 120 | 57 | 10 |
| Ashkenazi–Erfurt | 147 of 216 | 276 | 61 |
| Within the Italian Jewish sample | 16 of 45 | 41 | 17 |
| Within the Ashkenazi sample | 78 of 153 | 99 | 16 |
| Within Erfurt | 65 of 66 | 307 | 150 |

The [directly observed medieval alleles](outputs/agreement.tsv) agreed more often with each matched modern participant than with other members of that participant's group. At transversions, which are less sensitive to ancient DNA damage, the advantage was 8.46 percentage points in the Italian Jewish comparison and 7.23 points in the Ashkenazi comparison. These checks use additional markers in the same regions.

## What does Erfurt add?

We simulated three periods of separation followed by isolation, and a fourth history with separation in 200–500 CE and renewed exchange in 900–1200 CE. A [registered test](DESIGN.md) asked whether the measurements could distinguish these histories when the correct answer was known. Each history supplied 1,200 independent test panels.

![Simulation recovery with and without Erfurt and the number of simulated panels reaching the observed count](figures/comparison.png)

The modern samples alone identified the right history in **50.8%** of simulations. Adding the comparisons between modern people and Erfurt raised recovery to **57.4%**. Including pairs within Erfurt brought it to **58.1%**. In the [paired comparison](outputs/gain.tsv), adding all Erfurt measurements corrected 717 assignments and changed 365 correct assignments to errors, a net gain of 7.3 percentage points. The simulation interval for that gain was 6.0–8.7 percentage points.

The ability to distinguish histories depends on the question. Given only the earliest and latest isolation models, the method selected the right one [95.2% of the time](outputs/power.tsv). Given early isolation and early separation followed by exchange, accuracy fell to 78.7%. In the four-way test it recovered only 28.4% of intermediate separations. The study required 80% overall and 70% for every history.

## Why the number of matches matters

Under the tested population sizes and detection model, **none of 1,200 early-isolation simulations reached 56 Italian–Ashkenazi segments**. With separation in 500–900 CE, 43 panels reached that count. With separation in 900–1200 CE, 431 did. Six reached it under the two-period history. These [simulation frequencies](outputs/tail_tests.tsv) describe the behavior of each model. They depend on the range of ancestral population sizes, the amount and timing of exchange, and how segments were detected.

Three findings limit the interpretation.

* **The histories also need to describe the other comparisons.** All four missed the [joint fit threshold](outputs/fit.tsv). Within the modern Ashkenazi sample we observed 99 segments. The lower endpoints of the models' central 95% prediction intervals were 127–143. An exploratory version with shorter contractions and a different growth history brought 99 inside all five of its prediction intervals.
* **One long segment changes the result.** Of the 56 modern cross-community segments, 36 measured 8–10 centimorgans and only one exceeded 14. That chromosome 4 match measured 22.93 centimorgans, or 22.76 under alternative frequency estimates. All [615 additional markers](outputs/quarters.tsv), including 113 transversions, permitted sharing. Neither partner had an overlapping match to the Erfurt core in the [archived comparison](outputs/leverage.tsv). Removing just this segment brought late separation inside the fit threshold. Pooling all lengths above the 12-centimorgan cutoff also admitted intermediate separation. The [exploratory checks](FOLLOWUP.md) provide no secure date for this segment.
* **Medieval pairs lose short segments.** The search recovered 91.4% of known 10-centimorgan stretches with modern missingness, 79.2% in mixed pairs and [68.4% within Erfurt](outputs/quality.tsv). The last result fell short of the 70% requirement. Dropping the within-Erfurt comparison leaves most of the timing information intact.

The exploratory comparison also allowed a separate episode of contact in 1450–1750 CE. It produced a segment of at least 20 centimorgans in [76 of 1,200 panels](outputs/tail_tests.tsv), yet only five panels reached 56 matches in total. With the shorter contractions and the upper length bins pooled, four of the five histories met the fit threshold. The earliest isolation model was the exception. The unusually long match and the abundance of shorter segments place different demands on a demographic explanation.

## A narrower question for a larger sample

With 40 simulated Italian Jewish and 72 simulated Ashkenazi participants and the same 12 Erfurt individuals, the four-way accuracy reached 64.6%. For the narrower question of early isolation versus renewed medieval exchange it reached **86.4%**, with [90.4% and 82.4% recovery](outputs/recall.tsv) respectively. These are projections under the same imperfect models. A useful next test would first require a population history that also reproduces sharing within the modern groups. It could then ask whether a larger independent sample supports continued exchange.

The [methods](METHODS.md) give the demographic assumptions, public data sources, [recovery by history](outputs/confusion.tsv), [sensitivity tests](outputs/tail_fit.tsv), [decision checks](outputs/decisions.tsv) and reproduction instructions.
