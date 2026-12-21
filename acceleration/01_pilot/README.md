# Faster reconstruction and repeatable network searches

Two different changes saved time on the GEEKOM workstation. **Processing more chromosome regions in parallel preserved the single-file reconstructions. Splitting the discovery calculation between the CPU and GPU reproduced the complete medieval replay in 49 seconds, down from 71 seconds.** The two savings apply to different parts of the research.

The most consequential result concerns how we group people for reconstruction. Sending four inputs through GLIMPSE2 together roughly halved the time under the former thread allocation. It also changed some calls, including which genotype probabilities cleared the 99% confidence threshold. The fastest configuration gave different results on its second run.

![Two timing comparisons for chromosome reconstruction and the complete medieval discovery replay](figures/timing.svg)

## Which schedule to use for the primary study

The [earlier Tàrrega and Erfurt analysis](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/stage3_glimpse2_impute.py) sent a list of 32 alignments to each GLIMPSE2 job. The [single-file pilot](DESIGN.md) reproduced the scheduling pattern in which one person occupies the entire list. We tested both the size of that list and the number of chromosome regions in progress at once.

For the [12-thread comparison](BATCH.md), we held the input work constant. We had one suitable public alignment available, from a person buried at Hvar in 300–500 CE. We made four technical inputs by retaining all, three quarters, half and one quarter of the filtered reads on chromosome 22. Every method processed all four inputs across the same 12 regions. The numbers below are the mean of two runs in opposite order. Times cover regional reconstruction and indexing.

| Files processed together | Concurrent regions | Threads per region | Time | Exact repeat | Agrees with single-file baseline |
| ---: | ---: | ---: | ---: | --- | --- |
| 1 | 6 | 2 | 32.58 s | Yes | Baseline |
| 1 | 12 | 1 | 18.87 s | Yes | Yes |
| 4 | 6 | 2 | 15.92 s | No | No |
| 4 | 12 | 1 | 16.48 s | Yes | No |

There are two defensible choices, depending on the evidence that needs to carry forward.

* **To reproduce the existing single-file work**, run 12 regions at once with one thread each. The [timing comparison](outputs/schedules.tsv) saved 42% under the same CPU allocation. Every audited call and probability matched. This also agrees with the four-thread experiment on all 15 regions, where time fell from 29.54 to 15.53 seconds and the final joined chromosome matched at all 15,801 extracted panel markers.
* **For a new batched analysis**, test one thread per region and fix the input list and order. The four-file run took 0.56 seconds longer than the fastest method. Both repeats agreed across all 48 input-region combinations, including the transversion checks. The two-thread batch showed a difference somewhere in every combination on repeat. The [hash comparison](outputs/repeatability.tsv) captures whether any phased call or probability changed in each combination. It does not measure the number of individual changes between repeats.

At one thread per region, batching saved only 12.6% over the faster separate-file run, below the registered 20% criterion. The two optimizations recover much of the same time. Extrapolating either result to 17 independent people would require an actual multi-person comparison.

### How much the calls changed

The repeatable four-file batch differed from single-file processing at **6,081 of 4,650,780 genotype records** (0.13%) after ignoring chromosome-copy order. Probabilities differed at 382,272 records. In 41,922 cases (0.90%) the maximum probability moved across 0.99. The corresponding [transversion comparison](outputs/batch_summary.tsv) found 1,819 changed genotypes and 12,527 confidence crossings among 1,379,900 records. The counts include overlapping region buffers and repeated observations of the same person.

Those differences matter because confidence determines which sites enter later checks. They give no estimate of the error rate, of the net change in confidence, or of how often a relationship call would change. A shared batch and a collection of single-file results need an explicit comparison before combining them. For the primary study, retain the previous checkpoints as a reference and compare a representative subset of the same inputs under the proposed batch. Check confidence eligibility, shared intervals and support in the original reads. The computational pilot examined none of the pending cross-era relationships.

### Where a custom GPU reconstruction could help

Across the 60 single-input regional jobs, the [program timers](outputs/profile.tsv) attributed about 82.6% of summed process time to the step GLIMPSE2 labels “HMM imputation.” The separate search for matching reference haplotypes accounted for another 11.2%. Parsing the reference panel accounted for 1.1% and reading the alignment for 0.3%. These times are local to the regional processes. They exclude network transfer, initial alignment and later relationship tests.

This pilot ran GLIMPSE2 2.1.0 on the CPU throughout. A [subsequent experiment](../02_glimpse/README.md) measured the components of that timer separately. The two probability calculations took 38.5% of elapsed time in the three-region CPU comparison. Preparing the selected references and rephasing accounted for much of the balance inside the timer. The follow-up reproduced the fixed batch with a custom CPU and GPU implementation. Neither experiment tested alignment for IND009 or subsequent relationships.

## What the Radeon accelerated

For the [discovery screen](screen.py), a missing observation contributes zero to both the mask and the centered genotype. At observed sites the centered codes are −1, 0 and 1. The number of jointly observed positions is the scalar product of the masks. Subtracting the product of the centered codes and dividing by two gives the mismatch count. The [GPU kernel](device.hip) prepares both panels, including a separate set of transversions. The [Radeon adapter](radeon.py) then computes the products for many pairs at once.

| Pairs on chromosome 22 | Original CPU, four workers | Fastest tested CPU | Radeon 8060S | Speed relative to fastest CPU |
| ---: | ---: | ---: | ---: | ---: |
| 16,000 | 48.29 ms | 20.94 ms | 3.80 ms | 5.50× |
| 128,000 | 63.74 ms | 39.74 ms | 7.63 ms | 5.21× |
| 512,000 | 121.20 ms | 72.94 ms | 23.10 ms | 3.16× |

The [six-run medians](outputs/screen_summary.tsv) include loading the selected rows from memory, GPU transfers and the return of usable results. The first device setup took 0.28 seconds separately. The largest case compared 1,024 queries against 500 references at 11,276 markers, including 1,645 transversions. The counts and missingness agreed exactly across [all tests](outputs/accuracy.tsv). The largest difference in normalized mismatch was 0.0000041.

### A small numerical difference propagated through calibration

We applied the accelerated calculation to the [frozen medieval replay](../../historical_network/06_replay/README.md), including all 22 autosomes. Calculating the weighted expectations on the GPU changed the order of floating-point additions. The resulting calibration changed all 2,053 numerical scores for scorable comparisons. **Every selected window and all 442 initial forecast ranks stayed the same.** The original verification check detected different bytes and stopped the run before any archived relationship result was revealed.

The [mixed version](end_to_end.py) calculates overlap and observed mismatch on the GPU and leaves the weighted expectation in the original CPU arithmetic. Calibration fell from 21.72 to 6.65 seconds. The [full comparison](outputs/reproduction.tsv) took 48.97 seconds against 71.31 seconds on the CPU, including the later decisions and audits. All 33 tables matched byte for byte. These are single runs. Other work and cache state can affect wall time. The mixed version is available as an opt-in replay without changing the archived analysis.

The workstation exposed its neural processor through the AMD driver. The study environment lacked the Python tools for custom neural processor kernels. We left the system configuration alone. The GPU already computes the integer counts exactly. Any neural processor implementation would need to improve on the mixed version including data movement. No neural processor speed was measured.

A [subsequent experiment](../04_reuse/README.md) ran the integer counts on the neural processor using an isolated AMD toolkit. It reproduced all 33 archived tables and cut the time for a fresh two-worker replay by 25.1% against a comparably loaded CPU run. The Radeon replay finished sooner under lighter background use. Reusing previous measurements gave the largest saving when extending the search within a fixed panel.

## Records

[Reproduction instructions](REPRODUCE.md) · [Input hashes](outputs/inputs.tsv) · [Machine time](outputs/resources.tsv) · [Test of the complete replay](REPLAY.md)

Five timed commands used about **8 minutes 6 seconds** of workstation time in total, using cached public data. The largest resident set reported for a process was 6.71 GiB. Temporary alignment and genotype files were removed from the pilot after each measurement. The primary study's files, checkpoints and scheduling code remain unchanged.
