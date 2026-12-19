# Reproducing the backward search

Run the commands from `modern_placement/04_backward` in a complete checkout. The local audit uses Python 3 and NumPy. It checks the registered repository files, the frozen modern screen, pair and interval selection, historical eligibility, numerical controls, route thresholds and peer rankings. It reconstructs the summaries from the compact tables and repeats the original and follow-up permutations of historical matches in a temporary directory. The separate figure check compares the SVG source to the saved data.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py
python3 -B figure.py --check
```

For a full replay, set `PUBLIC_CACHE` to the directory containing the paths marked `cache` in the [public input manifest](outputs/inputs.tsv). Each row identifies the source, relative location, size in bytes and SHA-256 digest. The [additional record](outputs/check_inputs.tsv) fixes the earlier compatibility results used in the follow-up. The replay requires Python, NumPy 2, h5py and a C++17 compiler installed as `g++` with OpenMP. It reads the original modern arrays, historical observations, map and annotations. It compiles three small libraries in a temporary directory and uses at most four low-priority worker threads. Set `TMPDIR` to a writable directory on the workstation's internal drive.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B verify.py --cache "$PUBLIC_CACHE"
```

The local audit took 77.84 seconds with 542 MiB peak resident memory. The full workstation replay took 134.76 seconds and peaked at 2.08 GiB. All computed tables matched byte for byte. We separately checked the figure source and visually inspected its rendering. The numerical tests include enumeration of all state histories in a three-marker model, simultaneous allele reversal, missing observations and the opposing-homozygote threshold. The full screen compares a sample of compiled modern calls with a scalar implementation and every historical start with a second calculation on 24 sampled people. The within-site comparison independently recomputes the registered counts up to the additional score thresholds for all previously subthreshold recipients.

## Study record

The [registration](DESIGN.md) and 28 original input records were fixed in commit `4bd78cc`. Commit `3eaf819` fixed the modern results and their [digests](outputs/frozen.tsv) before the historical search. The [site and overlap checks](SENSITIVITY.md) were specified in commit `1a80751` after the original historical results. The [intermediate-person comparison](WITHIN_SITE.md) was specified in commit `e0a1a96` after the additional site comparisons and second-step results. All follow-up comparisons are exploratory. Changed source files require a separate analysis. The frozen files refer to the registered versions.

To regenerate outputs in place, use the same environment and run the following in order.

```sh
nice -n 15 python3 -B prepare.py "$PUBLIC_CACHE"
nice -n 15 python3 -B modern.py
nice -n 15 python3 -B history.py "$PUBLIC_CACHE"
nice -n 15 python3 -B historical_screen.py "$PUBLIC_CACHE"
nice -n 15 python3 -B results.py
nice -n 15 python3 -B extend.py "$PUBLIC_CACHE"
nice -n 15 python3 -B sensitivity.py "$PUBLIC_CACHE"
nice -n 15 python3 -B exchange.py "$PUBLIC_CACHE"
python3 -B catalog.py
python3 -B figure.py
python3 -B verify.py
python3 -B figure.py --check
```

## How to read an interval

1. The [modern starts](outputs/seeds.tsv) give the public array rows, chromosome and inclusive GRCh37 positions of the first and last historical map markers in the window. The [genetic bounds](outputs/windows.tsv) are left inclusive and right exclusive. A and B identify the [Behar subset](../03_blind/outputs/labels.tsv) and the [retained Bray rows](../03_blind/REPRODUCE.md), numbered separately from zero. AA and BB are within-array pairs and AB joins the two arrays. The two likelihood columns are sums of natural log emission ratios on the two halves. `prior_spans` counts overlaps with the 163 starts of the earlier two-round study and the 54 segments of the forward study.
2. The [grids](outputs/grids.tsv), [counts per window](outputs/modern_windows.tsv), [idealized controls](outputs/implants.tsv) and [selected counts](outputs/sampling.tsv) give the opportunities before and after filtering. The three shift columns reassign the right half within the released groups. These are descriptive controls. The source labels identify sampling groups. In Behar, `diaspora` denotes membership in the released Other Jewish Diaspora category. `other` includes unlabeled participants. Small differences in release spelling can separate similar groups.
3. The [quality table](outputs/quality.tsv) retains excluded records and review fields. Follow `id` to the [first matches](outputs/hits.tsv) or [person-level denominators](outputs/recipients.tsv). Available contamination and damage estimates vary across studies. A missing estimate is recorded separately from a passing measurement. Each of the four [coverage masks](outputs/masks.tsv) uses the eligible quality rows in order. They store joint assessability, left and right passes, and the weaker joint threshold for expansion. Bytes have the first person in the least significant bit, followed by zlib compression and Base85 encoding.
4. In the first matches, `z` measures centered agreement and `ztv` its transversion counterpart. The ratio is one plus the centered mismatch divided by the background expectation. The zero and one columns split the numerator of excess agreement by proposed allele. Gain is the natural log likelihood difference from the all-background model. A priority hit with balanced support has positive cumulative excess in both directions and can serve as the more recent burial. The [primary summaries](outputs/recurrence.tsv) restrict reassignments to groups of at least five. The [full counts](outputs/historical_groups.tsv) include smaller groups. The [cross-tabulations](outputs/contacts.tsv) and [panel counts](outputs/panel_counts.tsv) describe occurrences, with no inferred membership for historical people.
5. The [second search](outputs/links.tsv) retains both failed and successful denominators. In [paths](outputs/paths.tsv), `already=1` means the earlier person passed the two original halves for that same start. The remaining people had a score of at least 1.5 on each half and positive transversion support. They enter through the more recent person's observations on the additional markers. The peer counts include the observed person. The tail is the descriptive fraction of usable peers at least as strong on both scores. Its conditioning on a passing path and many comparisons precludes interpreting it as a probability of relatedness. The [routes table](outputs/routes.tsv) counts distinct starts and recipients. The [cemetery table](outputs/focal_paths.tsv) supplies both dates and technical context alongside each comparison.
6. The [site checks](outputs/sensitivity.tsv), [German strata](outputs/germany.tsv), [Erfurt omissions](outputs/erfurt.tsv) and [overlap checks](outputs/overlap.tsv) address different sources of ambiguity. In the [within-site comparison](outputs/exchange.tsv), draw zero is the observed assignment. The [summary](outputs/exchange_summary.tsv) uses the initial additional scores before the half and likelihood filters. A zero denominator leaves the rate unavailable. All date bands use the historical roster's mean year. Full date ranges govern interpretation of a proposed sequence.
