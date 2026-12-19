# Running the single-person search

Use the study directory on GEEKOM. The prepared copy for this run is under `~/jewish-genetics/singleseed.44Bmu9jD/modern_placement/08_single_seed`. The public row codes are A0000–A1448 for Behar and B0000–B0466 for Bray. Each command takes one code. It accepts no personal genome files. The [participant table](outputs/participants.tsv) gives a summary for every code, including zero matches.

```bash
cd ~/jewish-genetics/singleseed.44Bmu9jD/modern_placement/08_single_seed
export STUDY_PYTHON="$HOME/jewish-genetics/.venv_study3/bin/python"
export PUBLIC_CACHE="$HOME/jewish-genetics"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=2
nice -n 19 ionice -c 3 "$STUDY_PYTHON" -B seed.py B0010 --out first_search
nice -n 19 ionice -c 3 "$STUDY_PYTHON" -B seed.py B0010 --rescan --out fresh_search
```

Use a fresh output name for each run. The first command reads the checked index. The second recomputes the modern and historical comparisons from the prepared grids and public calls without opening the index. It verifies the selected intervals against the frozen modern register after finding partners. Both use the same frozen choices from the medieval network. Run one rescan at a time per copy because the modern and historical kernels compile in the same work directory.

Each result under `work/queries/NAME/` has seven tab-separated files. Start with the summary. The partners file gives the supporting participant, interval, both half scores and earlier sample identifier where available. Join the other tables by `seed`, the identifier for a modern pair on a particular window. The hits file contains two-half matches. A historical match with both `priority` and `balanced` equal to 1 can lead to an earlier comparison. The earlier file gives the scores at extra markers. The queue combines repeated proposals for the same historical pair on the same window and retains every supporting start. The people file gives full dates and review flags.

The network file records each decision, including failed checks. The default `--policy expand` allows partners who pass the check to start searches in the next round. Use `fixed` to keep the same origin, `combined` to add interval reweighting, or `closed` to withhold all checks. All four policies share the modern and earlier-date screens. A replicated path requires both archived tests to pass on the same segment for every successive medieval pair. These segments can differ across pairs. A same-interval candidate additionally requires one continuous intersection of at least four centimorgans with the starting window across every step and a direct two-half match at the destination. Review remains pending for all proposed earlier pairs.

## Rebuilding from the registered inputs

Use a separate copy of the repository with a fresh ignored `work/` directory. Keep the existing small outputs as references. The [manifest](outputs/inputs.tsv) gives public accessions, paths relative to the repository or the public cache, byte counts and SHA-256 checksums. The run used Linux, Python 3.11, NumPy 2.4.6, h5py 3.16 and the system C++17 compiler with OpenMP. Set the environment above in the new study directory. All measurements use local public files. The run requires no downloads.

```bash
"$STUDY_PYTHON" -B provenance.py
bash run.sh prepare
bash run.sh scan
bash run.sh index
bash run.sh test
bash run.sh trace
nice -n 19 ionice -c 3 "$STUDY_PYTHON" -B verify.py
```

1. Preparation authenticates the inputs, rebuilds the modern calls, verifies the earlier stratified sample and freezes all starts. It reproduces the historical quality register for 5,922 people, including 5,137 eligible individuals, then pilots every 200th start. For a single fresh query, the released network decisions and this preparation suffice. The full historical scan is optional in that case.
2. The scan processes 41 groups of at most 1,024 starts. Restart this step after an interruption to reuse groups whose identifiers, version and output digests agree. The [block log](outputs/blocks.tsv) records the ranges and times.
3. Indexing recalculates all three archived policies at full depth, including 450 historical decisions. It withholds the audit until the choices are frozen and checks that the fourth policy stops expansion. It also compares every mask, hit and earlier route from the original 5,120 starts, with only the identifier mapping and order allowed to change. It builds a new read-only query index. Use a fresh work directory to rebuild an existing index.
4. Tests rescan [six individual rows](outputs/individual_tests.tsv) against all 1,915 potential partners each, covering all three array combinations and a participant with zero matches. They compare the historical results with the index and run every registered participant through the same query function. The worked example must give byte-identical reports from both modes. The follow-up trace checks two further people chosen after examining the chromosome 1 result. It builds the [comparison queue](outputs/review.tsv), [route counts](outputs/depth.tsv) and [distinct windows](outputs/continuity.tsv).
5. On a compact checkout, `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` checks source identities, counts, prior decisions, routes, interval intersections, deduplication and the example. With the index present it also rebuilds the comparison of earlier destinations against every direct match and other intermediate burial. The compact tables preserve the counts, destinations and their intersections. Recomputing all underlying observations requires the public cache.

## Scale and measured cost

The [workstation timings](outputs/timing.tsv) measure elapsed time inside fresh Python processes after initial imports. They exclude shell startup and file transfer. The scan used low priority and at most two numerical workers. Other CPU use averaged about 0.01 cores over the full scan. The estimate comes from operating-system counters and can fluctuate about zero on short queries. The scan peaked at about 2.02 GiB of resident memory. The completed working directory used about 401 MiB beyond the existing public inputs.

| Operation | Measured time |
| --- | ---: |
| Prepare the modern register | 12.43 seconds |
| Prepare the historical data | 23.66 seconds |
| Pilot 207 starts | 4.34 seconds |
| Scan all 41,315 starts | 369.29 seconds |
| Replay choices and build the index | 6.50 seconds |
| Recompute B0010 from prepared calls | 2.90 seconds |
| Query B0010 using the index | 0.038 seconds |
| Summarize all 1,916 participants in one process, including checks | 1.46 seconds |

The single-person partner search compares one person with N − 1 others. Building the entire modern register considers N(N − 1)/2 pairs. A panel of 10,000 would give 9,999 comparisons for one person and 49,995,000 for a full rebuild, about 5.2 and 27.3 times the present counts. Preparing a new panel still requires recalibration. These factors describe comparison counts. Machine time also depends on the number of markers and qualifying windows.

The historical screen compares each selected interval with each eligible historical person. Here 212,235,155 possible comparisons gave 142,495,448 with enough observations. Doubling either input doubles the possible comparisons. The next step compares qualifying matches and weaker earlier candidates within each window, so it can approach quadratic growth in historical people if both lists grow proportionally. The six-choice medieval search is bounded per entry. Indexed queries also hash the entire 29 MB database on opening. The scan measured discovery on prepared calls. It included no new sequencing downloads, imputation or independent relationship checks.
