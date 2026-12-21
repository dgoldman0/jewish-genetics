# Reusing the search and measuring the neural processor

**A second search can cost a small fraction of the first when the evidence panel stays fixed.** In the [medieval replay](../../historical_network/06_replay/README.md), adding 78 comparisons to 1,989 already measured took **6.67 seconds**. Computing the same 2,067 comparisons from scratch took **114.28 seconds**. Both runs shared GEEKOM with about 12 logical CPUs occupied by other work. The full search history, forecasts and audits came out the same.

That distinction matters for following a historical connection. Several routes through the network can lead back to a pair we have already examined. New information about a neighbor can change which stretch of DNA deserves attention, even if the two people's measured DNA stays exactly the same. Keeping only the previous winner would discard that possibility. Here the cache retained the local scores and segment bonuses for all **843 windows** per request. The replay reconsidered the windows, rankings and decisions in the original order, with the same restrictions on when it could see later evidence.

![Comparison of fresh and incremental search times on GEEKOM](figures/replay.svg)

The [incremental discovery system](../../historical_network/07_incremental/README.md) now applies this approach to new combinations and additional people from the registered public matrix. Its [operating guide](../../historical_network/07_incremental/REPRODUCE.md) covers CPU, Radeon and NPU calibration.

## What the cache buys

The 26 medieval people and 17 older targets already belonged to the public panel. We withheld the comparisons to the last three older targets in the frozen order, R51.SG, VEN013.AG and VEN015.AG. This left 26 × 3 requests for the extension. The original marker filters, 5,876-person background, 500 calibration references and independent partitions of the DNA remained fixed. The [input records](../../historical_network/06_replay/outputs/people.tsv) retain each person's dates, assay, genome build, damage and quality information.

The [first cache](outputs/reuse.tsv) stored the calibration and measurements for every answered request. Adding the withheld comparisons took 30.75 seconds against 97.61 seconds from scratch during lighter use. Scoring the 78 new pairs took only 1.39 seconds. Most of the remaining cost came from preparing 5,939 rows again.

The [compact version](outputs/compact.tsv) also stored the 43 filtered rows the search actually reads, with the frequencies and marker information calculated on the full background. Building the first 1,989 records from scratch took 102.94 seconds. After expansion the cache occupied **77.1 MB**. Each new process still verified the original public matrix, reapplied the marker split and reran the downstream checks. The extension took 6.67 seconds, of which 1.62 seconds went into scoring. Repeating the entire search with no new requests took 4.97 seconds.

The roughly 17-fold advantage applies to the extension once the cache exists. The build and extension together took 109.61 seconds. For a single complete search, the initial work still has to be done. The larger payoff comes from repeated experiments on the same observations. A changed input panel, order, measurement implementation or marker partition calls for a rebuild under this design. The experiment leaves open how much could be reused when genuinely new genomes enter the background panel.

## What the NPU can do

GEEKOM's neural processing unit (NPU) ran exact integer matrix products. It counted where two people both have observed DNA and how often the observations disagree. The CPU retained the frequency weighting and all scientific decisions. This uses the hardware without training a neural network.

The [first implementation](outputs/counts.tsv) took a median of 69.49 milliseconds for 128,000 pairs on chromosome 22. Repacking both panels in compiled code and reusing device buffers brought the median to 9.36 milliseconds in a separate trial. Retaining the 500 references across queries brought it to 5.26 milliseconds. The [fixed-reference comparison](outputs/fixed.tsv) rotated the order of execution and changed the queries each time.

| Pairs per request | Single CPU worker | Radeon GPU | NPU |
|---:|---:|---:|---:|
| 128,000 | 32.65 ms | 5.63 ms | 5.26 ms |
| 512,000 | 129.76 ms | 17.95 ms | 21.02 ms |

These six-run medians include preparing the queries and returning both sets of counts. [Initial reference preparation](outputs/preparation.tsv) is separate. Each accelerator was faster three times at the smaller size. The Radeon was faster all six times at the larger size. The NPU fell short of the [20% advantage](DESIGN.md) over the fastest existing method. Its practical attraction is a second place to run the count calculation when the Radeon has other work.

## Does that help the whole search?

The [all-chromosome audit](outputs/verify_counts.tsv) checked 5,939 rows against 500 references on 22 chromosomes, once for all search markers and once for transversions. The NPU matched the independent CPU counts and zero-overlap masks in **130,658,000** pair and marker-set comparisons. The [timed run](outputs/timed_counts.tsv) matched the audited arrays on every chromosome.

| Fresh computation | Calibration | Complete replay | Other logical CPUs in use |
|---|---:|---:|---:|
| CPU, lighter use | 41.46 s | 97.61 s | 0.95 |
| CPU, busier interval | 47.42 s | 114.28 s | 12.10 |
| CPU and NPU | 19.14 s | 85.56 s | 12.13 |
| CPU and Radeon | 13.33 s | 76.94 s | 9.23 |

The NPU reduced calibration time by 59.6% and the [complete replay](outputs/summary.tsv) by 25.1% against the busier CPU control. The calibration timing includes the separate NPU process, data staging and CPU weighting. The Radeon run finished first. The primary study's imputation workers became idle during that run. The Radeon implementation also overlaps device work with CPU arithmetic, which the NPU implementation handles in sequence. These single runs give a useful comparison of the programs under the observed loads. They leave the relative hardware speeds uncertain.

**Cache reuse and device acceleration save some of the same work.** Once calibration is cached, there is little for either accelerator to do in that step. For a stable panel, keeping the original measurements available is the first priority. For a new calibration, the NPU offers a tested way to leave the Radeon available. Running both devices concurrently and measuring any effect on the primary study remain open tests.

Across eight complete replays, all 33 archived result tables matched byte for byte. The underlying window arrays had the same digest in every run. These findings concern the computation on public data. They add no evidence for any particular relationship and give no estimate of GLIMPSE2 imputation speed.

The [reproduction guide](REPRODUCE.md) describes the software, provenance and verification. The 14 [recorded commands](outputs/resources.tsv) used 12 minutes 29 seconds of workstation time in total. The studies used isolated files and up to two low-priority CPU workers. The primary launcher, data and checkpoints stayed unchanged.
