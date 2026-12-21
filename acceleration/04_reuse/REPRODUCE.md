# Reproducing the fixed-panel experiments

## Checks without the workstation

Use Python 3.11 or later with NumPy in this directory.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B verify.py
python3 -B figure.py --check
```

The [verifier](verify.py) authenticates repository inputs, identifies the 78 withheld comparisons, checks the recorded digests, table counts, trial orders, result coverage and resource logs, runs three small cache tests and regenerates the [elapsed times](outputs/summary.tsv) and [count medians](outputs/count_summary.tsv). The [figure](figures/replay.svg) uses the complete timing records. Only the workstation commands recalculate measurements from the public matrix and compare the 33 regenerated tables to the archive.

## Workstation reproduction

Use an isolated copy of the repository. Preserve the previous studies and their outputs. In the new copy of this directory start with an empty `work/` and only [packages.tsv](outputs/packages.tsv) in `outputs/`. Supply the read-only public matrix at the relative location under `PUBLIC_CACHE` recorded in [inputs.tsv](outputs/inputs.tsv). The [source manifest](../../historical_network/06_replay/outputs/inputs.tsv) gives the original accessions, source revision identities, marker map and panel checksums.

The runs used Linux on a Ryzen AI Max+ 395 with an AMD Radeon 8060S, the ROCm libraries under `/opt/rocm/lib`, a RyzenAI-npu5 device with firmware 1.1.2.65 and permission to use the existing accelerator driver. GCC 15.2 compiled the local packing routine and original search code. The original replay used Python 3.11.18 with NumPy 2.4.6. An isolated Python 3.13.18 environment hosted the [AMD FastFlow SDK](https://github.com/Xilinx/mlir-aie/blob/main/docs/installFastFlowSDK.md), its IRON integer matrix operator and HRX device runtime. The [four pinned wheels](requirements.txt) total 399,790,137 bytes. The NPU client requires an HRX device buffer and stops if the runtime selects another backend.

Set `REPLAY_PYTHON` to the absolute path of the original Python executable. Run the following commands from the isolated directory. Set `CPU_LIST` to two available logical CPUs if the default pair 14 and 15 is unsuitable.

```sh
export PUBLIC_CACHE="$HOME/jewish-genetics"
export NPU_ENV="$PWD/work/npu"
mkdir -p work
export TMPDIR="$PWD/work"
uv venv --python 3.13 "$NPU_ENV"
uv pip install --python "$NPU_ENV/bin/python" --only-binary :all: --require-hashes -r requirements.txt
bash reproduce.sh --check
bash reproduce.sh
```

[The driver](reproduce.sh) sequences the individual commands used in the experiment. It uses idle I/O priority and niceness 19 for measured commands. The cache trials use two numerical workers with single-threaded math libraries. Accelerator tests use one device stream at a time. The fresh repeat was started during active primary imputation. The script makes no attempt to control background work. Check [resources.tsv](outputs/resources.tsv) for elapsed time and peak process resident memory from GNU time. These include startup and the final comparison with the archive. The principal replay stopwatch runs from the start of the direct search through the final audit and summaries. It includes checking the matrix digest and excludes the final file-by-file comparison. The report uses this stopwatch throughout.

## Implementation and scope

[The cache](reuse.py) binds calibration to the registered public inputs, original roster order, program digests, Python and NumPy versions, partition and targeting rules. It keys each request by ordered origin, target and retained fraction. Only an exact request can hit the cache. The registered comparison universe is fixed before withholding three targets. New combinations outside that universe require a new cache version. Each archive carries a separate SHA-256 checksum. A mismatch stops the run. These caches are specific to the measured build and host.

[The compact input](compact.py) retains 43 filtered genotype rows before the search partition is drawn. It uses the original split function and translates local indices back to the public roster. Requests for an absent row stop. A cached score provides the entire array of window values and bonuses. Reuse never supplies a decision, a downstream segment call or an audit outcome. The original screen and replay locks must pass in turn.

For [chromosome 22](integer.py), a usable call contributes one to a mask. The centered code is the genotype minus one, or zero at missing sites. The dot product of the masks gives the overlap. Subtracting the product sum of the codes gives twice the mismatch count, retaining half units exactly. Non-transversions and transversions are disjoint, so their integer sums recover the all-marker result. Multiplying signed 8-bit inputs into 32-bit outputs accommodates the full counts. The accelerator processes 256 by 512 output tiles and pads unused entries with zero. The [fixed-reference trial](reserved.py) uses a [compiled loop](pack.cpp) to write the operands into persistent buffers. The 500 reference rows stay in place. Each rotated batch advances its starting query by 257 positions. The first unmeasured round warms the buffers. Timing includes query preparation and retrieval. Zero packing and device times in the summary for methods without separate clocks indicate an unmeasured component.

The [whole-genome adapter](full.py) gives a [separate device process](all_counts.py) the search partition in anonymous shared memory. It preserves the twelve row blocks and counts each of 22 chromosomes. A separate verification run compares each grid against the CPU. Each timed grid must match its verified digest before the CPU applies the original weighted sums and calibration. The [Radeon control](gpu_control.py) reuses the earlier mixed implementation. The complete timings include setup with compiled device objects already available. The first synthetic command, including compilation and control checks, took 9.84 seconds.

Background activity is the change in system CPU seconds less the process and child CPU seconds divided by elapsed seconds. [The sampler](shared_run.py) also records the number of installed GLIMPSE2 workers at each endpoint. These measurements cannot attribute all outside activity to one study or separate shared memory bandwidth, clock speeds and temperature.
