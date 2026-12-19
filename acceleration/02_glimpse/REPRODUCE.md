# Reproducing the GLIMPSE2 timing and accuracy tests

The compact audit runs without a graphics processor or genetic data. Run these commands from `acceleration/02_glimpse` in the full repository with Python 3.11 or later.

```sh
python3 -B verify.py
python3 -B figure.py --check
```

The [verifier](verify.py) checks the repository inputs, coverage of iterations and chromosome copies, matching hashes and error counts, orders of the timed trials and the recomputed summaries. It compares the four-file results to the two archived batch trials with one CPU thread per region. Repeating the actual comparisons requires the public data. The [reference packing test](test_pack.cpp) exercises selected bits, unselected bits, partial bytes and words, repeated or unsorted columns and out-of-range indices. On a BMI2-capable x86 system it can run separately.

```sh
mkdir -p work
g++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all test_pack.cpp -o work/test_pack
work/test_pack
```

## Separate workstation build

Use a fresh isolated copy of the repository on the workstation, starting with an empty outputs directory for this study. The commands below write new tables to that copy. The [manifest](outputs/inputs.tsv) records the control executable, public data, source files, Ubuntu packages, loaded runtime libraries and experimental binaries. The run used GCC 15.2.0, the AMD Radeon 8060S target `gfx1151`, an AMD Ryzen AI Max+ 395, the HIP and HIPRTC shared libraries under `/opt/rocm/lib`, and the public tools environment's HTSlib 1.25. The ordered, paired vector calculation uses AVX-512 including BITALG, VL, DQ and BW. The CPU packing path requires BMI2. Use Python 3.11 with NumPy, pysam, cyvcf2 and h5py. The run used versions 2.4.6, 0.24.1, 0.35.1 and 3.16.0 respectively.

The [source archive](https://github.com/odelaneau/GLIMPSE/tree/698e2b0b2248c55e3dd012de06adc7392967579a) matched the revision reported by the installed program. Run the following commands in Bash. The download below obtains source code. All sequence data come from an existing public cache. Extract the development packages into the local build directory. The [upstream license](UPSTREAM_LICENSE) covers the original code.

```sh
set -eu
export PUBLIC_CACHE="$HOME/jewish-genetics"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p work/source work/deps outputs
export TMPDIR="$PWD/work"
rev=698e2b0b2248c55e3dd012de06adc7392967579a
curl -fsSL "https://codeload.github.com/odelaneau/GLIMPSE/tar.gz/$rev" -o work/source.tar.gz
echo 'c62e8183715ca54eedb9dcd203cf3e49927d5d74583642e69bb7f5626aaba639  work/source.tar.gz' | sha256sum -c -
tar -xzf work/source.tar.gz -C work/source --strip-components=1 \
    GLIMPSE-$rev/{phase,common,common.mk,versions,LICENSE}
(
    cd work/deps
    apt-get download libboost1.90-dev libboost-program-options1.90-dev \
        libboost-iostreams1.90-dev libboost-serialization1.90-dev libsimde-dev
    for package in *.deb
    do
        dpkg-deb -x "$package" .
    done
)
nice -n 15 bash build.sh
nice -n 15 python3 -B compile.py
```

The [integration script](integrate.py) checks the three upstream files that it changes. It edits a disposable copy in `work/build`. The installed program remains the external control. [The HIP compiler wrapper](compile.py) produces the device object using the runtime compiler. Full binary hashes can depend on build paths and tool versions. The controls compare the output records on the same workstation.

## Public data and trial sequence

The public cache has the directory layout shown in the manifest for the 1000 Genomes GRCh37 split reference regions, GLIMPSE2 and bcftools. The original public alignment from PRJEB78863, run ERR15663923, must be available at the [pilot's read-only input location](../01_pilot/regions.py) with the registered SHA-256. Use an isolated copy for any new cache layout. The [setup](pilot.py) rechecks the Hvar metadata, digest, chromosome lengths, sort order, selection of reads and count. The four read subsets must reproduce all four archived checksums.

Run with a quiet GPU. The first step below writes a filtered chromosome and index only to the isolated work directory. The comparison scripts use temporary directories there for reconstructed files. The three-region concurrent test follows qualification on the single-file timings. The field audit is a separate follow-up prompted by the differing full record hash from the parallel GPU summation. The [four-file trial](BATCH.md) uses twelve workers during reconstruction and four during verification, in separate steps. The [scheduling follow-up](SCHEDULING.md) repeats that workload with two assignments of three GPU clients and nine CPU regions, twelve GPU clients, and fresh CPU controls.

```sh
nice -n 15 python3 -B pilot.py setup
nice -n 15 /usr/bin/time -v -o work/single.time python3 -uB compare.py single
python3 -B report.py
# This experiment qualified the direct path. Use the result of the fresh timing comparison.
nice -n 15 /usr/bin/time -v -o work/parallel.time python3 -uB compare.py parallel direct
nice -n 15 /usr/bin/time -v -o work/fields.time python3 -uB fields.py
nice -n 15 /usr/bin/time -v -o work/workload.time python3 -uB workload.py
nice -n 15 /usr/bin/time -v -o work/schedule.time python3 -uB schedule.py
python3 -B collect.py
python3 -B report.py
python3 -B verify.py
python3 -B figure.py
```

Each invocation launches the phase executable with the default sampling settings and `--threads 1`. Timings include the program's own index creation. Both four-file experiments also run the separate bcftools index command used in the earlier batching comparison. The decoded digest covers the text from `bcftools view -H`, excluding command headers. The other hashes use the native arrays. In the four-file comparison the sample hashes include an ordered digest of chromosome, position, reference and alternate alleles, exactly as in the earlier trial.

The name `gpu` selects parallel GPU normalization. The `mixed` path retains two CPU normalization passes with eight lanes each. The `packed` path changes only CPU reference packing. Both `combined` and `direct` use that packing plus the paired CPU scan and the GPU posterior calculation. Only `direct` maps the checkpoint buffer for GPU reads. The prototype supports up to 2,048 conditioning states and one million variable positions per call. A failed dimension or processor check stops the experiment. The [scripts](compare.py) select these modes only for the isolated executable. The tests leave the primary launcher unchanged.

The scheduling test samples the system-wide busy percentage from the AMD GPU driver about every 250 milliseconds. It reads cumulative CPU counters from Linux, sums user, nice, system and interrupt time, and subtracts the process and child CPU seconds from resource accounting. Dividing by wall time estimates the number of logical CPUs working on other tasks. Kernel accounting, timer resolution and driver activity limit that estimate. The test measures conventional CPU and GPU activity. It has no per-job measure of memory bandwidth, power or heat.
