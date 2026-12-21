# Reproducing the acceleration pilot

The [input manifest](outputs/inputs.tsv) records the repository files, public data, compiled tools and GLIMPSE2 reference regions by byte count and SHA-256. The original Hvar alignment has accession ERR15663923 in PRJEB78863. Its 713,074,206 bytes must match the registered digest. The pilot reads the alignment without indexing or changing the source file. It never requests sequencing data over the network.

The [original plan](DESIGN.md) specifies a four-thread profiling experiment. After the screen timings, [the complete replay test](REPLAY.md) fixed the comparison of three calibration methods. The separate [batching design](BATCH.md) distinguishes changes in concurrency from the number of files processed in one invocation.

## Compact audit

Run from `acceleration/01_pilot` in the original checkout with Python 3.11 or later and NumPy.

```sh
python3 -B verify.py
python3 -B figure.py --check
```

The verifier checks the repository inputs against the manifest and reconstructs the summaries. It exercises the centered calculation with missing observations and every transversion mask extreme, checks all numerical gates and verifies that the complete replay attempts respected the original locks. It checks recorded sample sizes, call differences and output identities. Reproducing the measured times and the decoded record digests requires the workstation inputs.

## Workstation runs

Use an isolated checkout on Linux. Set `PUBLIC_CACHE` to the directory above the public relative paths in the manifest. Use the same cache layout for the GLIMPSE2 and bcftools executables, the binary references and the public panel. The workstation environment supplied Python 3.11, NumPy, pysam, cyvcf2, h5py, GCC and the AMD runtime libraries. The bench uses the Radeon 8060S target `gfx1151`. The GPU adapter uses the HIP runtime compiler, runtime API and hipBLAS from `/opt/rocm/lib`. No system compilation of HIP headers is required.

Commands below regenerate the measurements. Keep the archived checkout separate because each command writes its own timing files. Set `HVAR_BAM` to a verified public copy of the input. All transient alignments and genotype files use the pilot's ignored `work/` directory.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -uB regions.py --bam "$HVAR_BAM"
python3 -B components.py
nice -n 15 python3 -uB radeon.py
nice -n 15 python3 -uB screen.py
nice -n 15 python3 -uB end_to_end.py
nice -n 15 python3 -uB batch.py --bam "$HVAR_BAM"
python3 -B summary.py
python3 -B figure.py
python3 -B verify.py
```

The 12-thread batch experiment runs separately from the four-worker runs. The scripts compare decoded fields and exact table contents. Timings vary with machine load. The archived environment used Python 3.11.18, NumPy 2.4.6, pysam 0.24.1, cyvcf2 0.35.1 and h5py 3.16.0. The [resource ledger](outputs/resources.tsv) preserves GNU time measurements for the archived commands. The compact checks test the reported findings. An independent timing run can produce different call hashes or a different count of changed values.

## Interpreting the measurements

* [Region scheduling](regions.py) repeats chromosome 22 with two threads per region, then one, one and two. It reads the source sequentially and writes mapped primary reads for chromosome 22 with mapping quality at least 30, omitting marked duplicates, secondary and supplementary alignments. It masks two bases at each end by setting quality to two on reads longer than four bases. The [quality record](../../historical_network/06_replay/outputs/people.tsv) gives the Hvar burial's date of 300–500 CE, Twist capture assay, damage estimate of 0.092 and mitochondrial match interval of 0.988 to 1.000. Header lengths for chromosomes 1 and 22 must agree with GRCh37. The extraction reads the site map from the archived medieval panel. This pilot measures scheduling on a chromosome slice and omits whole-genome quality summaries.
* [Component timing](components.py) reads GLIMPSE2 log durations rounded to hundredths of a second. For each of 60 regional runs, it checks for 21 imputation entries, 20 selection entries and the input and output entries. The denominator is the sum of process wall times during phasing, excluding subsequent indexing. Work on concurrent regions overlaps in real time.
* [Input batching](batch.py) derives nested subsets of the same retained reads by taking the first four, three, two or one of every four consecutive records. Each has its own input name. Every schedule processes all four across the same 12 regions. The audit compares marker identity and order, both reported alleles, phase flags, genotype probabilities and the maximum probability threshold before chromosome joining. The [comparison counts](outputs/batch_checks.tsv) retain transversions separately. Only the technical workloads are compared. Repeated regions, overlapping buffers and repeated reads prevent a biological interpretation.
* [Matrix timing](screen.py) uses 5,876 reference-panel records to estimate allele frequencies on chromosome 22. It keeps sites with at least 50 observed genotypes and expected heterozygosity of at least 0.02. The first 32, 256 or 1,024 eligible query rows in stable panel order are compared with the 500 calibration rows selected by the original procedure. Six measured repetitions per size and method alternate order after warm-up. Array gathering, sample masks, both marker sets, device transfers and result preparation are timed. Loading the common panel, compiling the kernel and allocating reusable buffers on the first call are outside the repeated times.
* [The GPU adapter](radeon.py) compiles [the packing kernel](device.hip) at runtime. Its row matrices hold observation masks, centered genotype codes and weighted masks, with zero padding to the next multiple of 32. Exact overlap and mismatch counts are checked against the existing screen. The original ratio yields a half-integer mismatch count by multiplying by the expected value and rounding to the nearest half. The verifier also compares the shorter arithmetic against a direct scalar calculation.
* [The complete comparison](end_to_end.py) launches three separate processes using the same public cache. The adapter substitutes only the function producing calibration totals and restores it immediately afterwards. It honors both original digest checks before opening held observations. An isolated mixed run is available through `nice -n 15 python3 -uB end_to_end.py mixed` with the same thread limits. This writes timing and agreement information in `work/replay_mixed.tsv`. The archived study files remain unchanged.
