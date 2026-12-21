# Replaying the search

Run these commands from `historical_network/06_replay` in a checkout containing the registered source files. The [input manifest](outputs/inputs.tsv) identifies public accessions, project tables, upstream programs, byte counts and SHA-256 digests. The [design](DESIGN.md) specifies the primary test. [Subsequent comparisons](FOLLOWUP.md) use the frozen rankings and choices.

## Audit the compact results

Python 3.11 or later with NumPy suffices for the compact replay. The figure uses the Python standard library.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B verify.py
python3 -B figure.py --check
```

The verifier checks the public roster, digests of the repository inputs, direct priorities, nested thinning, segment selection, minimum counts and admission thresholds. It reconstructs the availability of each search origin and each partner before a round. In a temporary directory it replays the requests, checks both forecasts against their original digests and reconstructs the summaries, omissions, shared schedules, path intersections and census. It compares the resulting table inventory and bytes to the saved study. The direct measurements, interval updates, counts at reserved positions and substitution measurements are inputs to this compact check. Boundary tests include a path with a broken first step and synthetic forecast records with missing pairs, duplicate pairs and omitted segments. The original replay verifier keeps the later primary observations separate.

Run `python3 -B forecast_evaluation/verify.py` for the [cross-era evaluation](forecast_evaluation/README.md). This second check scores the locked predictions against the released primary observations in a temporary directory. It compares the resulting tables with the archived evaluation and independently checks marker density and chromosome location.

The local check took about two seconds with a peak resident size of 71 MiB. To redraw the [chromosome 10 figure](figures/trio.svg), run `python3 -B figure.py`. It reads the actual choices, segment coordinates and direct ranks for the overlapping trio.

## Regenerate the measurements

Set `PUBLIC_CACHE` to the directory containing the public matrix at the relative path for `matrix` in the manifest. The compressed matrix occupies 1,721,341,052 bytes. The complete run needs Linux, NumPy and a C compiler available as `gcc` for the historical segment model. The full replay used Python 3.11.18, NumPy 2.4.6 and GCC 15.2.0.

```sh
nice -n 15 python3 -B verify.py --cache "$PUBLIC_CACHE"
```

The full check starts from the archived direct calls and already computed primary-study segments. It verifies marker order, map, chromosome, transversion and person identity, regenerates the direct screen and checks its digest before reading the archived segments. It recalculates raw mismatch counts for both marker partitions and repeats the arithmetic independently when substituting partners. The final run regenerated all 33 result tables byte for byte in 68.43 seconds on GEEKOM with four low-priority workers. The largest resident set reported by GNU time was 6.71 GiB. The run uses about 30 MiB of temporary score and marker arrays. It requires no sequencing downloads or new imputation.

## Order of discovery and evaluation

1. The [design](DESIGN.md) and public [older roster](older.tsv) were registered at `8790ac2`. The [crosswalk](outputs/people.tsv) retains 31 distinct medieval people and the 17 older records. We kept I14852.AG.TW as the single medieval record for I14852. For I14738, I14740 and I14847, the imputed record is the capture library and direct observations come from the shotgun record. Five medieval people fell below the requirement that at least 65% of sites have genotype probability at least 0.99.
2. [Direct discovery](direct.py) used [the previous calibration](../05_discovery/measure.py), 5,876 historical people for allele frequencies and 500 reference people for pairwise scaling. The [partitions](outputs/partition.tsv) contain 442,422 search, 147,698 check and 147,213 final audit positions. We scored 325 unordered medieval comparisons, 650 directional comparisons at each reduced level and 442 comparisons across time. Fourteen directional comparisons lacked enough information at 10%. The 843 local windows use the archived map. The [first list of hashes](outputs/screen_lock.tsv) and direct forecasts were committed at `16ee8b7` before the archived segment lookup.
3. [Raw checks](checks.py) compare each of 320 eligible segments against positions outside the union of eligible segments for that pair. There were 170 passing segments at admission, 172 in the final partition and 122 passing in both. The [update table](outputs/updates.tsv) caches changes to winning windows or scores. The [replay](replay.py) can use an update only through an eligible partner checked in a previous round. The [second list of hashes](outputs/replay_lock.tsv), all 2,250 [requests](outputs/requests.tsv) and the updated forecast were committed at `1204576` before [opening the last partition](audit.py).
4. [Evaluation](results.py) follows each path from the start. A failed check at any step removes all later arrivals through that step from the connected count. In the [decision record](outputs/audit_log.tsv), `repeated` means the same segment passed twice for this pair, `linked` requires the preceding path to survive as well, and `nominated` requires four centimorgans of overlap with the window originally proposed for this pair. The [registered decisions](outputs/tests.tsv) and shared-budget plan were saved at `3e4a2b1`.
5. The [substitutions](exchange.py) keep each original choice of coordinates and outside baseline regions. The [shared search](shared.py) assigns checks in rounds, skipping pairs already taken and redistributing slots when a queue is exhausted. Results cover 100 orders for each of two starting sets and six policies. The [example schedule](outputs/example.tsv) records the first draw. In the [summary](outputs/shared.tsv), `repeated` counts distinct supported pairs. For `connected` an endpoint able to propose the pair by date must be reachable along audited links from some starting person by the end of three rounds. The two sets of controls and the plan for [endpoint checks](paths.py) were committed at `3ef34ce`.
6. The [path results](outputs/continuity.tsv) and plan to enumerate trios were recorded at `f93d909`. The [census](trios.py) examines every unordered trio once. It checks all date-eligible orders for two successive links. It then intersects segments supported in both partitions across all three pairs, requiring a common span of at least four centimorgans. The [evidence table](outputs/trios.tsv) gives the complete pairwise segments and mismatch counts. A missing directional rank denotes an unavailable search direction. The shared span is an intersection of coordinates. Allele agreement over that exact span and the assignment of chromosome copies are separate questions.

The [future evaluation](FORECAST.md) is separate. Its results are absent from the retrospective tables.
