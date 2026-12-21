# Reproducing the rephasing comparison

## Offline checks

Run these commands in this directory with Python 3.11 or later. They use the standard library and the public records in the repository. No accelerator or sequence files are required.

```sh
python3 -B verify.py
python3 -B figure.py --check
```

The [verifier](verify.py) checks repository input digests and public sample metadata. It recomputes the expected number of comparisons for each of 21 iterations, checks the two orders of all eight configurations and compares the stored output digests with the earlier installed controls. It regenerates the summaries and scheduling tables in a temporary directory. Six [scheduler tests](test_dispatch.py) use synthetic callbacks and at most two threads. Recomputing the actual genotype records requires the public data.

## Isolated workstation build

The trial used a Ryzen AI Max+ 395 with AVX-512 and BMI2, a Radeon 8060S with the HIP runtime for `gfx1151`, and the [previous isolated build](../02_glimpse/REPRODUCE.md) of GLIMPSE2 2.1.0 at revision [698e2b0](https://github.com/odelaneau/GLIMPSE/tree/698e2b0b2248c55e3dd012de06adc7392967579a). The [original license](../02_glimpse/UPSTREAM_LICENSE) applies to the upstream source. Preserve the earlier study's archived tables. Use a fresh copy of this repository with an empty `03_rephasing/work` directory and a writable `03_rephasing/outputs` directory.

For a fresh build of the dependency, follow the **Separate workstation build** section of the earlier instructions through extraction of the build dependencies. In that isolated copy, change `make -j4` to `make -j2` in the command stream with `sed 's/make -j4/make -j2/' build.sh | nice -n 19 ionice -c 3 bash` from the `02_glimpse` directory, then run `nice -n 19 ionice -c 3 python3 -B compile.py`. This preserves the archived build script. The earlier timing commands are unnecessary. The previous device object must match its recorded digest. The [instrumentation script](instrument.py) checks the source and creates a separate translation unit in a copy of the earlier build. [The build script](build.sh) links this copy without changing the installed executable.

Use the same public cache layout and Python environment as the earlier comparison. [Preparation](prepare.py) checks the identity of the public Hvar alignment from PRJEB78863, run ERR15663923, and the 1000 Genomes GRCh37 split references. The original setup also checks the previous region 14 reference. This experiment uses only regions 0 and 6. The sample is I33893.TW, dated to 300–500 CE, with Twist 1.4M capture, recorded damage of 0.092 and a mitochondrial interval of [0.988, 1.000] in the [source metadata](../../historical_network/06_replay/outputs/people.tsv). The common filter requires mapping quality of at least 30, excludes unmapped, secondary, duplicate and supplementary reads and sets the outer two base qualities at each end to 2 on reads longer than four bases. It retains 180,053 reads on chromosome 22.

From `03_rephasing` in the isolated copy, run the following commands in Bash.

```sh
set -euo pipefail
export PUBLIC_CACHE="$HOME/jewish-genetics"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p work outputs
export TMPDIR="$PWD/work"
nice -n 19 ionice -c 3 bash build.sh
nice -n 19 ionice -c 3 python3 -B prepare.py
nice -n 19 ionice -c 3 /usr/bin/time -v -o work/check.time python3 -uB bench.py
python3 -B collect.py
python3 -B offline.py
python3 -B report.py
python3 -B figure.py
python3 -B verify.py
python3 -B figure.py --check
```

[The serial comparison](bench.py) runs one target and one thread per region. Each invocation has its own output inside a temporary directory. After successful verification discard the temporary chromosome copy, its index and target list in the new work directory. Retain the public source alignment, reference panel and original build. The [resource record](outputs/resources.tsv) covers the comparison command and its children. The memory figure is the largest resident set reported by GNU time.

## Reading the numerical checks

For each region the installed executable supplies the baseline. The separate audit keeps the upstream sampling decisions and compares the variants with the same states. Each segment boundary contributes 64 matrix elements and their sum. Each uncertain heterozygous site contributes eight allele probabilities. The paired scan also compares eight state sums and their total at each position in each direction. Its implementation supports at most 2,048 reference states. Every audit requires bitwise equality and finite values.

The timed runs let the candidate calculations drive sampling. In [the timing table](outputs/times.tsv), `original` uses CPU imputation and `shared` uses the previous CPU packing, paired imputation scan and GPU reconstruction from shared checkpoints. Rephasing modes are `control` for the upstream calculation, `vector` for the one-pass CPU matrices and register sums, `radeon` for GPU matrices and CPU register sums, and `twin` for the paired scan with CPU matrices. Each region uses a forward and reversed ordering of these eight configurations.

The timer `rephase_s` surrounds the entire rephasing call. The paired scan includes saving intermediate rows in `flat_s`, so this component covers different work from the other three modes. For the Radeon, `matrix_s` measures gathering the inputs and `device_s` includes submitting the request and waiting for copied results. The stopwatch `wall_s` runs from process launch through exit. The comparison to installed output runs outside that timing. Native genotype and probability arrays have separate hashes for all records and transversions. The decoded hash covers all text records from `bcftools view -H`. It excludes headers and is subject to text formatting of other numeric fields.

## Replaying the dispatcher

[The dispatcher](dispatch.py) takes a list of regions with predicted CPU seconds. The application supplies a function that invokes one complete job for the given region and mode. That function owns the fixed ordered target list, seed, reference, one-thread setting and independent output paths. Mode `packed` uses CPU reference packing. Mode `direct` adds the previous mixed imputation. The dispatcher defaults to one worker and one GPU slot. An optional callback can lower or restore the number of GPU slots at each admission up to the initial limit. A failed call stops new admissions once the failure is observed, allows running calls to finish and propagates the exception.

[The replay](offline.py) uses the same admission and completion logic with a simulated clock. It ranks regions by their mean CPU time in [trials 4 and 5](../01_pilot/outputs/batch_jobs.tsv), with region number breaking ties. It consumes all completions at the same time before releasing the next group. The [assignment table](outputs/dispatch.tsv) records each job's source and timing. Service time enters the simulation only after selection.

* The CPU schedule uses recorded regional durations from the all-CPU packing trial in the corresponding round. Mixed schedules use durations from the fixed split by prior CPU time for unchanged assignments. This preserves the measured first wave. The six-worker comparison assumes those twelve-worker service times still apply with six active workers.
* The second wave can reuse three GPU slots. The favorable estimate multiplies each new job's CPU duration in the fixed split by the median ratio of mixed to CPU-only duration for regions 6, 10 and 11 in that round. The ratios were 0.847 and 0.877. The equal-time case leaves the job's CPU time unchanged. The congested case substitutes that region's time from the twelve-client GPU trial.
* The simulations leave the durations of all other jobs unchanged. They omit startup differences and changes in contention caused by moving jobs. The recorded gap between wall time and the longest process duration remains in [the observation table](outputs/observed.tsv). The scenarios measure sensitivity to missing timings. They give no probability for a particular outcome.
