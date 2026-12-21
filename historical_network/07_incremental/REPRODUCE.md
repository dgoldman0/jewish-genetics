# Using and verifying the incremental search

## Start a search

Run from this directory on the workstation in a repository copy with the [registered public matrix](outputs/inputs.tsv) under `PUBLIC_CACHE`. Only the relative public path in the manifest is read. The tested host used Linux, a Ryzen AI Max+ 395, GCC 15.2, Python 3.11.18, NumPy 2.4.6 and SQLite. The archive uses the original Python environment for the scientific calculations.

```sh
export PUBLIC_CACHE="$HOME/jewish-genetics"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export REPLAY_PYTHON="$PUBLIC_CACHE/.venv_study3/bin/python"
nice -n 19 ionice -c 3 "$REPLAY_PYTHON" -B discover.py --db incremental --out anchor replay
nice -n 19 ionice -c 3 "$REPLAY_PYTHON" -B discover.py --db incremental --out additions \
    search --roots I14898.AG I14901.AG
nice -n 19 ionice -c 3 "$REPLAY_PYTHON" -B discover.py --db incremental --out reduced \
    search --roots ROQ4 --targets I13862.AG I14738.AG I14898.AG I14901.AG
```

After the tests, these commands reuse the populated database. On an empty installation, the first command builds the panel. Starting directly with `search` also works. `replay` runs all the reference comparisons, measurements and audits. `seed` reproduces the engineering test with three targets held back. Each command writes a new directory under `work/` and preserves previous snapshots. Reuse the database name and choose a new output name for each search. The example and the test driver keep all computed pairs for the incremental run in `work/incremental.sqlite`. A different target list changes the comparison set for that invocation. Adding someone to the database leaves the original roster and all later default target lists intact.

Use `--roots all` for all 26 medieval starts. The default targets are the same 26 people. The original roster uses search identifiers, which can differ from the identity of the public assay. See [the original register](../06_replay/outputs/people.tsv). The catalogue accepts those 43 active identifiers plus 909 distinct additional identifiers in the [quality table](../../modern_placement/04_backward/outputs/quality.tsv) with passing release, both review and exclusion set to `none`, the matching build, date, assay and composition filters, and no duplicate of an original person. Only two of the 909 were tested as additions. A background member already contributed to population frequencies and may belong to the reference sample. Both test additions came from outside that background. The listed dates guide search direction. The program can score a comparison in advance, even if its dates later keep it off the request list.

The default policy follows a checked match. `--policy fixed` always asks from the original person. `--checks none` withholds every check. A live search reads **only the previous check partition** for covered pairs after recording the direct screen. Each round can ask for two people and there are three rounds. Pairs that lack coverage stay pending. A covered pair with no qualifying archived segment receives `no_tract`. The program reads the registered medieval archive. Using additional calls will require mapping their coverage and evidence rules to the same decisions.

The snapshot's `selection.tsv` records the roots, targets and exact row identities. `direct.tsv` contains the measured pairs, including comparisons prepared for possible later rounds. A full-depth comparison uses one stored orientation in both directions. `requests.tsv` gives the dated history that the model actually followed. `pending.tsv` retains requests awaiting checks, and `queue.tsv` gives the corresponding assay identifiers and window coordinates when that list has entries. The counts in the queue cover all search markers for the pair. The coordinates delimit the winning search window. Independent review must establish whether a shared tract exists and where it lies. The program sends nothing to a validator.

## What survives a new invocation

Every process checks the public source hashes, including the entire 1,721,341,052-byte matrix. The database identity covers the public manifest, measurement programs, toolchain versions and host. Each comparison key also includes the ordered people, retained fraction and hashes of the two rows with their fitted baselines. A checksum binds each stored payload to its key. Changed inputs, imports or a damaged record stop the operation. Choose a fresh database for a changed measurement context. A different public release requires registering and validating its new panel first.

The CPU fit masks non-background rows outside the initial roster before calibration. The selected 500 references determine the calibration parameters. A new person contributes only their own two mismatch baselines. The program recovers the search markers by matching unique chromosome and base-pair coordinates, decodes the requested calls and the 500 references and computes the original matrix products for each affected row block. Unused lanes repeat a query to preserve the dimensions and floating-point arithmetic of the original calculation. The program reads only the results at the requested positions. People in the same block share this calculation. The stored observations cover 442,422 search markers, including 73,900 transversions. Only the original medieval anchors have separate data for checks and audits.

The [SQLite store](ledger.py) admits one writer. A failed calculation or evidence check rolls the batch back. Readers check the records they use. Cached measurements include all 843 local scores and segment bonuses, including windows that lost a previous comparison. The caller rebuilds each decision history. The two archived evidence locks and all 33 tables must match before a full replay commits its measurements. The live search uses the full-depth fixed and expansion rules. The additional interval weighting, combined and unchecked policies remain in the historical replay.

## Optional hardware for a new database

CPU is the default. Pass `--build radeon` or `--build npu` before the action on the first command only. The Radeon uses the existing mixed HIP implementation. The neural processing unit (NPU) uses the [isolated FastFlow environment](../../acceleration/04_reuse/REPRODUCE.md) and exact integer counts. Set `NPU_PYTHON` to that environment's absolute Python path and prepend its bin directory to `PATH`. The NPU client uses two logical CPUs, set by `CPU_LIST` (default 14,15). The CPU performs all frequency weighting and ranking. Each device sees the complete original calibration matrix. The NPU calculation must match all 22 [previously checked count digests](../../acceleration/04_reuse/outputs/verify_counts.tsv). Accelerator failures stop the build. Subsequent additions and searches use CPU arithmetic and the stored panel.

## Reproduce the measurements

For a local check of the compact records run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. This compares input hashes, recorded measurements and the archived decisions, reconstructs the review queue and runs the small cache and routing tests. It uses the recorded public matrix hash. Full workstation reproduction reopens the matrix.

In an isolated checkout with an empty `work/`, set the environment above and supply the two optional devices. The groups below run sequentially. Each uses up to two numerical workers and one device at a time. GNU time records elapsed seconds and the maximum resident size of an individual process in KiB. The internal timer covers input checks, any build, scoring, validation, file comparisons and database commit. Python startup and final snapshot publication are outside that timer.

```sh
export PATH="$(dirname "$NPU_PYTHON"):$PATH"
export RAYON_NUM_THREADS=2 CMAKE_BUILD_PARALLEL_LEVEL=2 LLVM_PARALLEL_COMPILE_JOBS=2
for stage in base add routes control cpu npu radeon
do
    bash test.sh "$stage" || exit 1
done
nice -n 19 ionice -c 3 "$REPLAY_PYTHON" -B collect.py
"$REPLAY_PYTHON" -B verify.py
```

The [initial timings](outputs/initial.tsv) and [initial source record](outputs/initial_inputs.tsv) preserve the first implementation. Its count and window calculations are the same. The final build includes additional dependencies in the cache identity and automatically exports the review queue. The final series started from empty databases. The verifier compares the two series on measurements and request counts, allowing the timing and machine activity to differ. Other CPU activity is the system CPU time less this command and its children, divided by wall time. Worker counts describe only the two endpoints. The primary workload ran on its own schedule throughout.
