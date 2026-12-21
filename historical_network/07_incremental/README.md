# Adding people to a running search

We can now start from someone outside the original search, compare their DNA with the medieval communities and follow the evidence without rebuilding the model each time. The first test added two people buried at Erfurt. We masked their DNA before the initial CPU fit and saved baselines only for the 43 people then in the search. Bringing them in separately, together or from the beginning gave **the same 52 comparisons, down to the scores in all 843 windows per pair**.

The [earlier pilot](../../acceleration/04_reuse/README.md) held back requests for people whose data were already prepared. Here the search had to recover each person's DNA from the public source and estimate their usual rate of disagreement with the reference sample. Both already appear in the published data. Neither contributed to the 5,876-person population background or the 500 calibration references. This is the setting in which the model can grow most readily. A change to the population background can alter what counts as unusual sharing for everyone.

## When two searches reach the same person

Consider the man buried at Tàrrega in 1348 recorded as ROQ4. In a [test restricted to four possible partners](outputs/subset.tsv), the search first reached two people at Erfurt, I13862 and I14738. Their archived matches with ROQ4 passed the check that allows another round. Each then led to I14901, one of the two additions. The model kept both proposals and stopped at I14901. Neither proposal had an independent check.

There is a reason to preserve the detail of each route. I14738 led to I14901 on chromosome 7, and I13862 led to the same person on chromosome 1. Those are the stretches that ranked highest in screening. Validation could identify a different stretch, as it [did for the three original people](../06_replay/README.md). The restricted list also shaped the route. In the [larger search](outputs/mixed.tsv) with the same six opportunities to check a pair, the search from ROQ4 spent them all on members of the original panel.

Starting instead from the two additions produced [six requests apiece](outputs/queue.tsv). Both had the same 13 eligible medieval partners under the mean-date rule. Four names appeared on both lists. For each of those four, the two searches proposed different chromosomes. With six places drawn from thirteen, some recurrence is easy to obtain. **The immediate gain is a set of specific comparisons to check.** The two paths to I14901 illustrate why a name can recur even when a single inherited segment connecting everyone remains elusive.

## What the evidence allowed

The [two additions](outputs/additions.tsv), I14898 and I14901, have published date ranges of 1282–1389 calibrated CE and 1250–1400 CE. We used the recorded means of 1335 and 1325 to order the search. Their overlapping date ranges leave the order of their lives uncertain. The public 1240k capture data passed the existing GRCh37 review. I14898 had 38,106 observed sites on the search partition, including 5,929 transversions. I14901 had 21,532 and 3,434 respectively. Transversions provide a second comparison less sensitive to characteristic ancient DNA damage.

We computed [all 26 comparisons for each person](outputs/direct.tsv) before the date restriction. Fifty-one had an eligible local window. For I14901 and the Tàrrega individual ROQ7, 7,602 overlapping observations included 1,232 transversions across the genome. None of the 843 windows met the local scoring criteria. That sparse result survived every repetition.

The [checked search](outputs/routes.tsv) at full depth reproduced the original 150 requests from 25 medieval starting people. A further starting person had no date-eligible partner. Of the 150 requests, 79 came through another person. Withholding the checks left exactly the same 325 direct measurements available. All 150 requests then remained pending and none opened a branch. The ability to change a search without repeating those measurements matters as more comparisons become available. The model keeps the observations and reconsiders what they permit.

## Cost of a second search

The [final runs](outputs/runs.tsv) used two low-priority CPU workers on GEEKOM. Under light use, the complete CPU replay took **97.46 seconds** from scratch. After the measurements were saved, the same replay took **4.05 seconds**, including the checks and audit. With 78 of the 2,067 measurements still to do, it took **5.56 seconds**. Building the initial 1,989 measurements took 100.05 seconds. The first build spent 6.71 seconds longer preparing the panel than the fresh full run did. The saving begins when we use the model again.

| Task | About 12 other logical CPUs busy | Less than one other logical CPU busy |
|---|---:|---:|
| Finish 78 comparisons and replay | 6.65 s | 5.56 s |
| Repeat the full replay | 4.75 s | 4.05 s |
| Add the two people separately | 19.48 s | 16.57 s |
| Rerun their two searches together | 1.09 s | 0.93 s |

The [first series](outputs/initial.tsv) overlapped the primary imputation study. These four operations took about 17–20% longer during the busier interval. The two series ran at different times with small implementation changes, so the figures describe working conditions. The comparison leaves the contribution of each competing process uncertain.

**Batching both additions took 8.51 seconds** during light use. The two people occupy the same calibration block, so we could read the 500 reference rows and run that block once. The time per batch depends on how many blocks the new people occupy. Once both were available, a larger search used 377 saved comparisons and needed just one new measurement. It took 1.03 seconds. The database then held 2,120 measurements for 45 people in 73.1 MB.

A new database still needs calibration. The Radeon and the neural processing unit (NPU) count observed sites and disagreements. The CPU retains all frequency weighting and decisions. The NPU uses exact integer arithmetic without training a neural network.

| Fresh build with 52 comparisons | Prepare panel | Calibrate | Complete search |
|---|---:|---:|---:|
| CPU | 25.12 s | 41.73 s | 68.52 s |
| CPU and NPU | 25.19 s | 18.59 s | 45.45 s |
| CPU and Radeon | 30.09 s | 11.51 s | 43.31 s |

Other work occupied about one logical CPU during each of these runs. The Radeon finished calibration fastest. Its run also spent about five additional seconds preparing the panel, leaving only two seconds between the two accelerated searches. One run under these conditions gives limited precision for comparing devices. The NPU offers a way to keep the Radeon available. When the background stays fixed, reusing the database and adding both people together took about one eighth of the fresh CPU time.

Each approach recovered the same [individual baselines](outputs/baselines.tsv). Across both series, **all 14 complete replays matched all 33 archived tables byte for byte**, including the forecasts and audits. The full window scores and bonuses matched the reference CPU calculation. The 42 timed commands used 17 minutes 11 seconds of workstation time in total. The [verifier](verify.py) also tests interrupted writes, corrupted records, changed identities and the separation between untested and checked pairs.

## What comes next

The [review queue](outputs/queue.tsv) records the two assays, reference coordinates and winning window for each of the 12 proposals. The primary relationship study can test whether a segment exists and whether it survives independent checks. Incorporating a new set of calls requires verifying which pairs the study actually tested and how each segment passed review. The [17 older forecasts](../06_replay/FORECAST.md) retain their original locks.

For modern placement this makes it practical to try additional historical starting points and compare where they lead. The evidence for carrying a particular ancestral connection through those people still has to come from the DNA they share. The timings concern the historical search. The cost of imputing genomes from reads and checking the proposed relationships remains separate.

The [design](DESIGN.md) sets out the controls. The [operating guide](REPRODUCE.md) covers the command line, public inputs, device options and reproduction.
