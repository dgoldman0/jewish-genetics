# Qornet ed-Deir and Erfurt after six sequencing runs

**The evidence for sharing strengthened inside the eight centimorgans common to the two proposals. The full lengths of both proposals now look less likely.** We can compare the two women at 400 positions on chromosome 3 outside the original marker panel. The 330 positions added since the pilot also favor sharing on their own. The evidence varies across the interval, and three other stretches of chromosome 3 give stronger results for the same women. The pair remains an open lead in the Jewish network.

## The two burials

[Haber and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/) dated the woman known as QED-7 at Qornet ed-Deir in Mount Lebanon to 237–389 CE. In earlier searches she ranked first for [two burials in southern Italy and Ottoman Anatolia](../14_independent_search/README.md). The question here concerns a particular woman in [Erfurt's medieval Jewish cemetery](https://doi.org/10.1016/j.cell.2022.11.002). I14741 died at about 16–20 years of age. Her [direct date of 1285–1389 CE](../07_erfurt_zeytinliada/outputs/burials.tsv) puts at least 896 years between the two women on the published ranges. The excavation register associates her with grave 13 and flags a possible stray find.

Four modern starting comparisons led to [two proposals](../15_qed7_erfurt/outputs/proposals.tsv). The first, W0147, covers 57–69 centimorgans (cM). The second, W0148, covers 61–73 cM. The proposals use the same two historical genomes and had only one other historical person for comparison. Before examining the sequencing reads we fixed their intersection, **61–69 cM**, as the primary test. We kept that interval through the [pilot](../16_qed7_reads/README.md) and [extension](DESIGN.md).

## What changed with more reads

We combined five further public runs with the pilot. The six runs represent 14.9% of QED-7's archived read ends from one library. Removing 54,309 duplicate fragments across the runs left [1,118,278 chromosome 3 fragments](outputs/duplicates.tsv) and a mean usable depth of 0.226×. Outside the proposed region, [3,192 of 3,345 observations](outputs/identity.tsv) agreed with the archived QED-7 record. The next closest record, her relative QED-2, agreed at 2,865. QED-7 also ranked first on transversions, the changes less susceptible to characteristic ancient DNA damage. Erfurt's capture data stayed fixed throughout.

A positive score favors the model in which the women share one chromosome copy across the interval. We simulated background sharing and one shared copy 4,096 times each at the observed read depths. The background column counts scores at least as high as the observed score. Sensitivity measures how often a simulated shared copy scored above the background 95th percentile at that fixed location.

| Evidence at 61–69 cM | Positions | Log likelihood ratio | Background at least as high | Sensitivity |
|---|---:|---:|---:|---:|
| Pilot | 70 | +0.41 | 474 (11.6%) | 60.4% |
| Six runs together | 400 | +1.81 | 85 (2.1%) | 98.3% |
| Newly covered positions alone | 330 | +1.46 | 107 (2.6%) | 97.1% |
| Stricter end trimming and mapping | 323 | +1.70 | 90 (2.2%) | 96.5% |
| Transversions alone | 87 | +2.12 | 136 (3.3%) | 66.8% |
| Fragments clear of every archive marker | 321 | +3.22 | 56 (1.4%) | 96.0% |

The [new positions](outputs/additional.tsv) had no usable QED-7 observation in the pilot. Their agreement persisted with stricter filtering. For the 72 new transversions alone, the score was positive and 228 of 4,096 simulated background scores reached it (5.6%). The expanded [full comparison](outputs/scores.tsv) also remained positive with the worldwide reference. The samples, library and surrounding chromosome are shared across these tests. Nearby markers can travel together.

The 98.3% figure describes detection in the simulation. The probability that these two women were relatives remains unknown. Their observed score was low even among simulated shared copies. Only 197 of 4,096 (4.8%) scored as low or lower. This leaves room for sharing over part of the interval, broader population affinity and differences between the historical samples and the reference populations.

## Where the evidence changes

Under the primary filter, the 61–65 cM half scored −0.14 and the 65–69 cM half scored +1.95. The pilot had favored the first half. Additional sites alone scored −1.36 and +2.81 respectively. Both halves scored positively with stricter trimming and separately on transversions. The [requirement for two positive halves](outputs/interpretation.tsv) applies to the primary filter. Its failure leaves the continuity of the proposed copy unresolved.

Adding the first proposal's outer 4 cM brings the score down to −3.14. Adding the second proposal's outer 4 cM brings it to −0.73. Only 6 and 35 of the 4,096 full-copy simulations respectively scored as low. Both windows also scored below zero with stricter filtering. Transversions still favored sharing in both, and the worldwide frequency reference changed both scores to positive. The evidence therefore weighs less favorably on the longer spans, with enough disagreement between checks to keep both proposals open.

One base at [72.43 cM](outputs/influence.tsv) had contributed much of the pilot score in the second window. The original fragment remains the only usable QED-7 observation at that position, five bases from the nearer end. The additional runs supplied 96 new positions between 69 and 73 cM. The net contribution from that outer 4 cM [changed](outputs/filters.tsv) from +1.50 in the pilot to −2.54. The influential base lies outside the common interval and contributes nothing to its improved score.

## How unusual is this for the same two people?

The most densely covered of the [24 comparison windows](outputs/controls.tsv) had 390 positions. None matched the target's 400. The original rule requires ten windows at least as dense. The [pilot coverage study](../16_qed7_reads/CONTROLS.md) anticipated the difficulty because the Erfurt reads cover more eligible positions in the target than in any of the controls.

We separately simulated background scores at [each window's own coverage](outputs/background.tsv). Three of the 24 windows ranked ahead of the original target, at 80–88, 128–136 and 208–216 cM. The strongest, **128–136 cM**, scored +7.27 at 299 positions. Eight simulated background scores out of 4,096 reached it. The pilot had already given a positive score at 48 positions there and the [251 newly covered positions](outputs/additional_controls.tsv) gave +3.37 on their own. This window came to attention through the comparison itself. Its rank warrants a separate check and carries no search-wide significance level. We retained the original endpoints and decision rule.

## Implications for the Jewish network

The woman from Erfurt has [14 accepted segments with seven other people buried there](../16_qed7_reads/outputs/network.tsv). Her only accepted chromosome 3 segment, shared with I13867, runs from 85.29 to 102.52 cM. It lies beyond both original proposals. Even the 80–88 cM comparison window meets it for only 2.71 cM by the recorded map, short of the [4 cM needed to carry an interval through the network](../../historical_network/10_network_update/README.md). The strongest control window lies farther along the chromosome.

The additional data give us a better reason to study what the two women shared. The recurrence of agreement elsewhere on chromosome 3 also makes it harder to assign that agreement to a single family connection. Multiple communities could have drawn ancestry from some of the same populations over the intervening centuries. The present comparison cannot establish how widely the pattern circulated, a migration route, a pedigree or the religious affiliation of the family at Qornet ed-Deir. No segment enters the accepted Jewish network from this study.

## The value of the five additional runs

The [pilot forecast](../16_qed7_reads/outputs/projection.tsv) put the median number of comparable sites at 279 or 471 under two yield assumptions. We observed 400. Sensitivity at those sites was close to the upper forecast. For transversions, observed sensitivity was 66.8%, between the two forecasts of 59.2% and 72.8%.

The five files totaled 3.95 GB. The [run](outputs/summary.tsv) took 1 hour 48 minutes from the first transfer through the repeat analysis. Transfer calls occupied about 50 minutes including retries, and merging and alignment took 55 minutes. One file required a [301,689-byte replacement block](outputs/recovery.tsv) before its full archive digest matched. Peak memory across processing steps was 7.0 GiB. Temporary files occupied an estimated 3.3 GB at peak, including the failed download and paused retry. The [reproduction guide](REPRODUCTION.md) describes the recovery, source checks and the ten numerical tables reproduced byte for byte.

The one unused file contains 18.23 GB. At the measured rates its transfer would take about four hours and its alignment and merging about six hours. Its main gain would be greater sensitivity on transversions. It cannot increase the supply of Erfurt reads. The clearest next question is how often people with comparable coverage and population backgrounds resemble I14741 or QED-7 at the same locations. That comparison would help distinguish a shared population pattern from an unusually close match between these two people.
