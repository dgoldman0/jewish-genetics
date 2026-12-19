# Where the next GLIMPSE2 speedup came from

**The most promising change kept rephasing on the CPU.** GLIMPSE2 first estimates the likely DNA sequence on each chromosome copy. Rephasing then considers how to join the two copies across successive segments. In the [previous prototype](../02_glimpse/README.md) the Radeon already helped with the first calculation. For the second, a CPU routine that reads the reference copies once per segment boundary saved time in both test regions and both trial orders.

With the earlier CPU and GPU improvements enabled, the new routine reduced mean rephasing time for the two regions from 1.898 to 1.787 seconds, a **5.8% saving**. The two complete jobs took 5.781 seconds on average, down from 5.984 seconds. Rephasing accounts for 0.111 seconds of that 0.203-second difference. Other work also fluctuated on the shared workstation. The observed 3.4% reduction in elapsed time gives a reason to test this combination on a larger batch. Its effect on production throughput remains open.

![Times for both orders of the two-region rephasing comparison](figures/rephasing.svg)

Each point sums the rephasing times of two single-threaded jobs run in succession. The [individual timings](outputs/times.tsv) and [two-order means](outputs/summary.tsv) include device setup and data movement. The timing control uses the original calculations in the instrumented build. The installed executable supplies the independent output control.

## Why a faster GPU might help less here

At a segment boundary, GLIMPSE2 evaluates eight possibilities on each side. The [CPU routine](rephase.inc) accumulates all 64 combinations on a single pass through the reference copies. It also keeps the two allele sums for uncertain sites in processor registers. With the earlier mixed imputation enabled, boundary work fell from 100 to 37 milliseconds across the two regions. Combining uncertain sites took 286 milliseconds, down from 352.

The [Radeon alternative](boundary.hip) used the same CPU change at uncertain sites. It collected the inputs for all the boundaries and evaluated the matrices together on the device. Collecting those inputs alone took 44 milliseconds. Device setup took another 13 milliseconds and executing the request and returning the results took 32. Even an instantaneous device calculation would leave more work here than the CPU needed to finish the matrices. A more useful design change would let the device consume data where they are produced. These timings concern rephasing on this workstation. The earlier imputation calculation gives the device different work.

A [third implementation](twin.inc) advanced the forward and backward calculations simultaneously. It had to retain intermediate rows until the opposite scan arrived. With mixed imputation it took 1.851 seconds to rephase the two regions. With CPU imputation alone it gave the shortest mean elapsed time, 7.418 seconds, compared with 7.493 for the simpler CPU change. The simpler routine had the shortest mean rephasing time in both comparisons.

## When to give the GPU another job

The [dispatcher](dispatch.py) ranks waiting regions by the duration of earlier CPU runs. It assigns the longest eligible jobs to the available GPU slots, counts each GPU job against the worker limit and releases the slot when the job finishes. Changing the limit affects future assignments. Each job keeps the original ordered list of target samples. That matters because [changing the batch](../01_pilot/README.md) can change the genetic output.

The earlier [120 process measurements](../02_glimpse/outputs/schedule.tsv) describe two rounds of five schedules. In every schedule the longest process duration fell within 5.4 milliseconds of the [recorded wall time](outputs/observed.tsv). With twelve workers for twelve jobs, the dispatcher reproduced the fixed allocation to regions 6, 10 and 11. All the other regions had started by the time a device slot opened.

With six workers the dispatcher could reuse all three device slots. The extra assignments went to regions 5, 3 and 7. Their times with only three GPU clients remain unknown. The [offline replay](outputs/replay.tsv) shows how much the result depends on them. Each entry is a simulated finishing time in seconds, excluding launch and shutdown overhead.

| Six workers for twelve jobs | Round 1 | Round 2 |
|---|---:|---:|
| CPU only, with faster reference packing | 25.34 | 25.42 |
| Fixed three GPU jobs | 23.63 | 24.37 |
| Reuse slots, assume proportional savings | 23.63 | 23.90 |
| Reuse slots, assume equal CPU and GPU times | 23.63 | 24.37 |
| Reuse slots, assume durations seen with twelve GPU clients | 25.89 | 27.12 |

In the favorable case, speeding up three more jobs saved nothing in the first round. Region 1 still finished last on the CPU. In the second round the same policy let region 7 finish earlier and saved 0.46 seconds before region 1 became the last job. Under the congested assumption, reuse cost 2.25 to 2.75 seconds. The fixed allocation remains the better starting point for a live comparison. The first measurements worth adding are the three missing regional times under limited GPU load.

## What matched

One public Hvar sample, I33893.TW, supplied both regions of chromosome 22. Region 0 served for development and region 6 for a separate implementation check. All **11,134,917 [intermediate comparisons](outputs/paired.tsv)** matched bit for bit. This count includes repeated calculations across 21 iterations and three variants. The paired scan included four iterations with an uncertain site at the exact center.

Across 32 timed runs, the [sampled outputs](outputs/agreement.tsv) matched the installed program on decoded records, phased and unordered genotypes, stored genotype probabilities and eligibility at a maximum genotype probability of 0.99. Each pair of regions contained 203,617 records, including 61,620 transversions. The scheduling data came from four technical inputs derived from the same individual. These checks establish computational agreement on the tested inputs. Biological accuracy, shared segments and relationships require their own evidence.

The [registered design](DESIGN.md), [input checksums](outputs/inputs.tsv) and [reproduction instructions](REPRODUCE.md) cover both experiments. The serial comparison and its audits took [2 minutes 33 seconds](outputs/resources.tsv) on GEEKOM, excluding preparation, development and compilation. The primary study retained its launcher, worker allocation and checkpoints. All multi-worker comparisons here used saved measurements.
