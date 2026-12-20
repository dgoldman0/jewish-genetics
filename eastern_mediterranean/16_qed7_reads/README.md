# A first read comparison between Qornet ed-Deir and Erfurt

**The proposed chromosome 3 link remains open.** The smallest sequencing file for the Roman-period woman QED-7 provided 70 new positions for comparison with I14741 from medieval Erfurt in the eight centimorgans common to both proposals. Agreement there was modest. The stronger result in the longer 61–73 centimorgan window depends heavily on one base near the end of a single Lebanese fragment, outside the common interval.

## Where the proposed link would enter the network

[Haber and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/) dated QED-7 at Qornet ed-Deir in Mount Lebanon to 237–389 CE. She ranked first for both Venosa and İznik in the [earlier Mediterranean comparison](../14_independent_search/README.md). A separate search starting with modern people brought her into comparison with a woman aged about 16–20 years at death from [Erfurt's medieval Jewish cemetery](https://doi.org/10.1016/j.cell.2022.11.002). The [burial record](../07_erfurt_zeytinliada/outputs/burials.tsv) associates I14741 with grave 13 and flags a possible stray find. Her direct date of 1285–1389 CE leaves at least 896 years between the two women on the published ranges.

I14741 already shares [14 segments retained in the main network](outputs/network.tsv) with seven other people buried at Erfurt. Her only such segment on chromosome 3 runs from 85.29 to 102.52 centimorgans (cM), shared with I13867. The proposed stretches of 57–69 and 61–73 cM lie entirely outside it. Even if the new comparison eventually establishes a shared copy, the present network gives us no way to follow that copy from I14741 into another Erfurt family.

The [earlier audit](../15_qed7_erfurt/README.md) traced both proposals to the same ancient genomes and just one other usable historical comparison. The broad scan detected only 23.8% of simulated copies covering the 8 cM intersection. Here we knew where to look and could ask a different question. Do the two women also agree at positions omitted from the entire 1,243,531-marker archive panel?

## What the reads show

We aligned the smallest [public sequencing run for QED-7](https://www.ebi.ac.uk/ena/browser/api/xml/ERR3210477), selected by file size, and compared it with the released Erfurt alignment. This run accounts for 2.02% of QED-7's archived read ends. After merging pairs and removing duplicate fragments, 154,641 chromosome 3 fragments yielded a mean usable depth of 0.031×. Outside both windows the reads agreed with QED-7's archived calls in [503 of 526 observations](outputs/identity.tsv), compared with 453 for her relative QED-2 and 440 and 438 for the two other people tested from the site. Erfurt counts matched the earlier extraction at all 86,470 chromosome 3 panel positions. The two samples come from different assays, shotgun sequencing in Lebanon and targeted capture in Erfurt.

The [registered test](DESIGN.md) compares one shared copy with background sharing at observed read depths. Positive scores favor one shared copy in this model. The background column counts simulations reaching the observed score. Sensitivity counts how often a simulated shared copy scored above the background 95th percentile at that fixed location. Each condition used 4,096 simulations.

| Chromosome 3 span | New sites | Log likelihood ratio | Background at least as high | Sensitivity | Score after stricter filtering |
|---|---:|---:|---:|---:|---:|
| **61–69 cM, primary** | **70** | **+0.41** | **474 (11.6%)** | **60.4%** | **−0.35** |
| 57–69 cM, first proposal | 104 | −0.33 | 627 (15.3%) | 72.5% | −1.21 |
| 61–73 cM, second proposal | 91 | +1.91 | 124 (3.0%) | 70.6% | −0.21 |

The two halves of the common interval [scored](outputs/scores.tsv) +0.90 and −0.49. Its 15 transversions, the changes less susceptible to characteristic ancient DNA damage, scored +0.23. The worldwide reference gave +0.73. Excluding entire reads that touched any archive marker left 54 positions and a score of +0.70. Stricter end trimming and mapping quality left 59 positions and reversed the sign. None of the [24 comparison windows](outputs/controls.tsv) elsewhere on chromosome 3 reached 70 positions. The planned comparison with at least ten windows of equal or greater density was unavailable.

The primary score fell below the threshold for prioritizing the interval. It also lay well within the simulated distribution for one shared copy, with 937 of 4,096 trials scoring as low or lower. Sensitivity fell short of the 80% required to weigh a low score against sharing across the full interval. The [decision](outputs/interpretation.tsv) therefore leaves the pair open. These sensitivity estimates describe a single score. They give no probability of kinship. The positions are new, yet both analyses use the same historical specimens and nearby markers can travel together.

## Why the longer window stood out

The 61–73 cM proposal exceeded its simulated background threshold. Even restricting the comparison to molecules clear of the archive panel gave a positive score of +2.64, reached by 64 of 4,096 background trials. This overlapping window was a secondary check. Its rank describes the comparison at that location, with no adjustment for earlier searches or multiple windows.

A [breakdown after scoring](FILTERS.md) traced +1.50 of the +1.91 units to the 21 sites between 69 and 73 cM. A single transition at [chromosome 3 position 55,481,983 on GRCh37](outputs/influence.tsv), at 72.43 cM, contributed +1.23. Both Erfurt observations passed the stricter filter. The only QED-7 observation had mapping quality 37 and five bases between it and the nearer fragment end. Trimming eight bases removed it. The remaining evidence from 69 to 73 cM under the stricter filter contributed +0.14. A genuine observation can also be lost this close to a fragment end.

Across 61–73 cM, the stricter filter [removed 17 positions](outputs/filters.tsv). Nine lost coverage in QED-7 alone, seven in Erfurt alone and one in both women. More QED-7 fragments could directly test the influential base. Their greater value would be to show whether agreement extends across the proposed interval, including the weaker half from 65 to 69 cM.

## How much would further sequencing data add?

The [seven archive files](outputs/archive.tsv) come from one library. All 90,891 index entries describe unaligned reads. A chromosome-only download is unavailable from those files. The pilot transferred 576 MB in 5 minutes 15 seconds including a restart, then took 18 seconds to merge and 8 minutes 16 seconds to align with 12 worker threads. We retained the sorted chromosome 3 fragments for joint duplicate removal across runs.

The [forecast](outputs/projection.tsv) uses the Erfurt observations at 1,961 eligible sites in the common interval. The two ends of each range give the medians under half the pilot's usable yield per additional read and under the same yield. They describe assumptions about future data, outside the observed pilot.

| Data available for QED-7 | Additional download | Comparable sites | Sensitivity at all sites | Sensitivity at transversions alone |
|---|---:|---:|---:|---:|
| Pilot, observed depths | Complete | 70 | 60.4% | 25.0% |
| All six small runs, projected | 3.95 GB | 279–471 | 93.9–98.0% | 59.2–72.8% |
| All seven runs, projected | 22.19 GB | 1,209–1,662 | 100% median in both simulations | 95.1–98.8% |

The five other small runs offer the largest gain per hour. At the [measured rates](outputs/performance.tsv), they would take about 36 minutes to transfer and 55 minutes to merge and align. Allow roughly 1 hour 35–45 minutes including checks. The [estimate for all remaining files](outputs/budget.tsv) is 3 hours 22 minutes of transfer and 6 hours 56 minutes of merging and alignment before checks. Its main extra value is the stronger test on transversions alone. The pilot peaked at 5.1 GiB of memory. With one input at a time and chunks the size of the pilot, allow 8 GiB of memory and about 3 GB or 22 GB of temporary space respectively. Archive delays, machine load, repeated molecules and variation in sample quality could change these estimates.

Each forecast uses 32 simulated depth profiles and 512 comparisons per condition per profile. Even a median of 512 successful trials leaves room for misses. The projections omit the other decision criteria, differences between the ancient populations and reference donors, and errors concentrated near read ends. Any expanded analysis would need to measure its actual coverage and sensitivity anew.

**Deeper sequencing has a limit here.** The [Erfurt reads](outputs/supply.tsv) cover 1,961 eligible sites in the target, more than the 1,812 in the densest comparison window. In a [separate planning exercise](CONTROLS.md), we estimated future coverage both from the common interval and from the observed depth in each window. [None of the 4,096 simulated profiles in any of eight conditions](outputs/availability.tsv) supplied ten equally dense comparisons. Additional reads can improve the test of a shared copy and help weigh evidence against one. The original criterion for prioritizing a positive result will probably remain unavailable even with the largest file.

## Historical implications

The network places the young woman from Erfurt among several people who shared long stretches of DNA within the cemetery. What drew attention to QED-7 was the recurrence of the same woman from Mount Lebanon in comparisons with burials on different Mediterranean shores. The chromosome 3 observation gives those two lines of inquiry a specific point of contact to test. So far the strongest additional evidence concerns a position outside the stretch common to the two searches. The evidence leaves ordinary population sharing, chance agreement and a shorter inherited segment in play. It adds no accepted connection to the Jewish network and leaves the religious affiliation of the Lebanese family open.

The [reproduction guide](REPRODUCTION.md) records the public sources, filters, simulations, technical corrections and verification steps.
