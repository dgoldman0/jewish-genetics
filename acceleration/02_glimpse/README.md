# Sharing reconstruction between the CPU and the Radeon

**The schedule with the lowest median time gave the GPU the three regions that had previously taken longest on the CPU.** On the GEEKOM workstation the four-file batch took 13.10 seconds, down 23.1% from 17.03 seconds with the installed GLIMPSE2 program. Giving the GPU all twelve regions took 17.11 seconds. The same computation that saved time in a few regions lost its advantage when every job used the same device.

The CPU improvement alone brought the batch down to 15.35 seconds. Adding the mixed calculation on three regions saved another 2.24 seconds, or 14.6%. This falls short of the [20% threshold against both CPU controls](SCHEDULING.md). The split schedule is a candidate for a wider trial. The primary study keeps its existing executable, batch choices and checkpoints.

A [follow-up on rephasing and scheduling](../03_rephasing/README.md) found that reading the reference copies once per segment boundary on the CPU shortened rephasing by 5.8% alongside mixed imputation in two serial regions. A replay of the timings below showed that assigning more work when GPU slots open can help only if jobs are still waiting. The effect on a live batch remains unmeasured.

## Reconstructing a fixed batch

Each job reconstructed one region of chromosome 22 for the same four inputs. We kept the original order and the original sampling settings, launched all twelve regions together and used one CPU thread per region. Each input contained a different share of the same public Hvar alignment. This choice let us compare the new program directly with the [archived workload](../01_pilot/BATCH.md).

In the [initial four-file comparison](outputs/batch_summary.tsv), the installed CPU program took 16.47 and 18.31 seconds. Giving all twelve jobs access to the Radeon took 17.83 and 18.26 seconds. The smaller experiment’s gain disappeared at this level of concurrency. Some other work overlapped the second CPU run. The 1.85-second difference between the CPU runs exceeded the 0.65-second difference between the two methods' medians. We measured background activity during a separate [scheduling comparison](SCHEDULING.md) to see whether the result depended on the shared workstation.

The [monitored repeats](outputs/schedule_summary.tsv) used the same twelve regional processes in each row. The second round reversed the order of the methods. Times include starting the processes, writing their results and indexing the files. Each GPU job also uses one CPU thread. Jobs left on the CPU in the split schedules use faster reference packing.

| Method | First round | Second round | Median | Mean GPU activity in each round |
| --- | ---: | ---: | ---: | ---: |
| Installed CPU program | 17.11 s | 16.96 s | 17.03 s | 0%, 0% |
| Faster CPU reference packing | 15.45 s | 15.24 s | 15.35 s | 0%, 0.3% |
| GPU for the three largest marker lists | 15.89 s | 13.22 s | 14.56 s | 29%, 34% |
| GPU for the three longest prior CPU runs | 12.68 s | 13.53 s | 13.10 s | 35%, 34% |
| GPU for all twelve regions | 17.68 s | 16.53 s | 17.11 s | 89%, 94% |

Other work occupied an estimated 0.72 to 1.83 of the machine's 32 logical CPUs across the ten runs. All 120 [regional outputs](outputs/schedule.tsv) reproduced the decoded batch records. The timing differences therefore concern the cost of producing the same result.

The two scheduling rules chose regions 6 and 10 in common. The count of markers put region 4 third. Both earlier CPU runs put region 11 third by elapsed time. The first input check caught this difference before any scheduling trial ran. We recorded [both rules](SCHEDULING.md) and tested them separately. Selecting by past run time was fastest in the first round and selecting by marker count was fastest in the second. The evidence for limiting simultaneous GPU use is stronger than the evidence for which three regions to choose.

### Did the shared workstation matter?

One pair of runs came especially close in background activity. With all twelve jobs using the GPU, other work occupied an estimated 1.29 logical CPUs and the batch took 17.68 seconds. With only the three historically slowest jobs using it, other work occupied 1.26 logical CPUs and the batch took 13.53 seconds. GPU activity averaged 89% and 34% respectively. The [system counters](outputs/load.tsv) include every user of the GPU. During the CPU controls the device averaged at most 0.3% activity.

These observations favor contention among the reconstruction jobs themselves as a substantial part of the slowdown. A regional batch ends when its last process finishes. Accelerating a few long regions can shorten the wait for every other result. Sending every region to the same device puts those long jobs in competition with shorter ones that could finish independently on the CPU.

The trials do not establish the cost of any other job. The comparison with similar CPU use spans two different rounds and was identified after measurement. Average use can conceal short bursts. We did not isolate the effects of shared memory bandwidth, processor clocks or heat. With two observations per method, small timing differences could change on a quieter machine.

## What the original timer measured

The [earlier benchmark](../01_pilot/outputs/profile.tsv) assigned 82.6% of summed regional process time to “HMM imputation.” That label covers an entire sequence of operations inside [GLIMPSE2](https://github.com/odelaneau/GLIMPSE/blob/698e2b0b2248c55e3dd012de06adc7392967579a/phase/src/caller/caller_algorithm.cpp). For each person the program prepares a set of reference haplotypes, infers missing alleles for each chromosome copy, samples from those probabilities and reconsiders how the two copies fit together. The last operation is called rephasing.

We added separate timers to a copy of GLIMPSE2 2.1.0 built from the same revision as the installed program. In the [three-region CPU comparison](outputs/profile.tsv) the per-person work took 80.8% of elapsed time. Inside it, inferring the probabilities took 4.00 of 10.41 seconds, or **38.5%**. Rephasing took another 2.80 seconds and preparing the selected references took 1.54 seconds. The earlier and current percentages cover different sets of regions and runs. They describe the same broad operation.

![Time to reconstruct three regions with the original and accelerated programs, followed by the timing breakdown](figures/regional.svg)

### Which calculations moved

At each position the hidden Markov model estimates how well the observed DNA fits each of up to 2,000 reference chromosome copies in this test. The next position depends on a sum over those possibilities. That dependency recurs thousands of times along the chromosome. The first device implementation used just two GPU workgroups for the sequential part of each calculation, one for each direction. On the first region the [parallel GPU calculation](blocks.hip) increased complete reconstruction time from 2.74 to 4.01 seconds.

The mixed implementation leaves those sums on the CPU. It [advances the two directions together](paired.inc) in the same order of arithmetic as the original program. Every 16 positions it saves enough information for the Radeon to reconstruct the intervening state probabilities in many short blocks at once. The device reads the checkpoints directly from shared memory. A separate [CPU change](pack.hpp) copies several selected reference alleles in one instruction, preserving their order. The original program still chooses the references, samples the two copies and rephases them.

For the three regions processed one after another, that CPU packing change alone cut [elapsed time](outputs/summary.tsv) from 10.50 to 9.52 seconds. Adding the paired CPU calculation and GPU blocks reduced it to 8.05 seconds, a further 15.4% saving. Processing the same three regions simultaneously took 4.19 seconds on the installed program and 3.29 seconds with the combined changes. The gain includes CPU improvements. The experiment does not isolate the contribution of the Radeon from the paired CPU calculation.

## Why the numerical checks matter

The [first GPU variant](outputs/intermediate.tsv) changed the order in which state probabilities were added. In the first region, 1,965,107 of 5,809,188 intermediate entries changed. The largest absolute difference was 0.00000441. The [stored genotype calls and probabilities](outputs/agreement.tsv) still agreed. An additional [comparison of native output fields](outputs/fields.tsv) found changes in 35,918 estimates of alternate allele frequency among the target samples and 24 imputation quality scores. GLIMPSE2 [rounds stored probabilities and dosage](https://github.com/odelaneau/GLIMPSE/blob/698e2b0b2248c55e3dd012de06adc7392967579a/phase/src/io/genotype_writer.cpp) and uses finer precision to calculate the frequency. A comparison limited to genotypes would have missed the discrepancy.

Each mixed implementation matched all 25,009,320 intermediate entries across the three regions. In timed runs, the program sampled directly from the accelerated results. Both rounds reproduced all 297,730 decoded records, including 87,517 transversions. The fastest version also matched the native numeric fields. The three-region comparison includes overlapping buffers. These are repeated calculations on one person's DNA.

In the four-file comparison, all 390,665,520 [intermediate probabilities](outputs/batch_intermediate.tsv) matched, including 254,358,200 at sites that varied among the selected reference haplotypes. The remaining entries came from the calculation at fixed sites on the CPU. In both timed rounds all 48 combinations of file and region matched the previous one-thread batch on phased calls and probabilities, including the separate transversion check. The [hashes](outputs/batch_agreement.tsv) cover 4,650,780 genotype records per round, including 1,379,900 transversion records.

These results preserve the distinction in the [batching pilot](../01_pilot/README.md). A fixed batch repeated exactly. Changing the composition of that batch had already changed some calls. Reproducing a chosen computation leaves the underlying question of biological accuracy open. The trial used one public alignment from Hvar, dated to 300–500 CE, and three subsets of its reads. Four independent people may produce a different workload. Tests of shared segments and cross-era relationships remain with the primary study.

## Scope and records

The [input manifest](outputs/inputs.tsv) identifies the public alignment I33893.TW from study PRJEB78863, run ERR15663923, the 1000 Genomes GRCh37 reference regions, the source revision and build inputs. The [registered design](DESIGN.md) describes the single-input comparisons. The [four-file design](BATCH.md) and [scheduling follow-up](SCHEDULING.md) extend the comparison to the previous workload. [Reproduction instructions](REPRODUCE.md) cover the isolated build, checks and timing commands.

The five [comparison commands](outputs/resources.tsv) took 9 minutes 53 seconds of workstation time altogether. This excludes building the software, preparing the common input and development runs. The logged memory peaks are per process. All genetic inputs were already available on the workstation. The measured savings apply to regional reconstruction. Downloading reads, alignment and subsequent relationship testing fall outside those timings.
