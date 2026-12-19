# Reproducing the comparison

Run these commands from `modern_placement/03_blind` in the complete repository. The compact audit uses Python 3 and NumPy. It checks the input records available in Git, the frozen scores and the medieval interval selection. It verifies the marker counts and screening rules for the recorded discoveries, reconstructs the matches from the masks, checks the window boundaries and repeats the summaries, chromosome tests, original shuffles and figure calculation. It also checks the recorded distribution of the follow-up shuffles.

```sh
python3 -B verify.py
```

The full replay requires NumPy 2, h5py and the public data products in the [49 input records](outputs/inputs.tsv). Set `PUBLIC_CACHE` to the root directory containing the paths marked `cache`. These include the archived imputed chromosomes, observed historical matrix, reference map, modern arrays and earlier marker split. The manifest identifies the public source, relative path, byte count and SHA-256 digest of each input. The replay reads the caches in place and writes only to a temporary directory.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B verify.py --cache "$PUBLIC_CACHE"
```

The compact audit ran with NumPy 2.3.3. The full replay with NumPy 2.4.6 took 21.32 seconds on one low-priority worker and peaked at 1.70 GiB of resident memory. All input digests matched. The replay regenerated the score and result tables byte for byte, including the post-reveal comparisons, and reproduced the SVG source. We also inspected the rendered [figure](figures/windows.svg).

## What was fixed before each comparison

* The [design](DESIGN.md) and input manifest were recorded in commit `d7dd0ad`, using the earlier studies at `2958068`. Commit `7e3b72e` fixed the [medieval allele requirements](outputs/frozen.tsv). Each digest covers the ordered historical coordinates and the required allele or unresolved state at each position.
* Commit `e7abac4` recorded the [scoring code and results](outputs/locked.tsv) before the 1,449 Behar [population labels](outputs/labels.tsv) entered the analysis. The scoring step selected array rows by exclusion of the pilot. The reveal checks the lock and the correspondence of the pilot labels to the source. Bray was a separate comparison with a known sampling background.
* Commit `3eada9c` recorded the original results and the [two follow-up tests](FOLLOWUP.md). Commit `e706483` recorded those results and the [joint compatibility check](COMPATIBILITY.md) before that check ran. The follow-ups describe the selected intervals. They do not provide independent replication.

To regenerate the tables in place with the registered inputs, use the same environment and run the following commands in order. A changed input or a difference in any locked output stops the reveal. Additional samples belong in a separate comparison.

```sh
nice -n 15 python3 -B run.py "$PUBLIC_CACHE"
python3 -B reveal.py "$PUBLIC_CACHE"
python3 -B summarize.py
nice -n 15 python3 -B followup.py "$PUBLIC_CACHE"
nice -n 15 python3 -B compatibility.py "$PUBLIC_CACHE"
python3 -B figure.py
python3 -B verify.py
```

## Reading the records

**Medieval evidence.** [Segments](outputs/segments.tsv) give inclusive GRCh37 coordinates for each original span. [Windows](outputs/windows.tsv) give the first and last retained historical positions and the genetic bounds in centimorgans. Identifiers beginning with S denote the new segments. A suffix beginning with w denotes an eight-centimorgan window. Overlapping full spans share a region identifier beginning with R. The 24 intervals beginning with P are selected pilot examples. The [recovery check](outputs/recovery.tsv) recovered 23. The remaining example, P22, had no conflicts at 47 discovery markers. Its 3.02 expected conflicts fell below the minimum of four. These selected examples cannot estimate specificity.

The [quality records](outputs/quality.tsv) cover 31 people from the two Jewish cemeteries and 68 regional comparisons. They retain the source dates, assays, warnings and missing fields. The upper X-chromosome contamination estimate for the Italian comparison SNN004 exceeded 5%, so it was excluded. Only one Greek record qualified, below the minimum of two people per country at each marker. The pooled comparison therefore uses available measurements from France, Germany, Italy, Lebanon, Spain and Turkey. [Concordance](outputs/ancient_alignment.tsv) compares imputed homozygotes with direct calls to check allele orientation.

**Modern arrays.** The [aligned marker sets](outputs/grids.tsv) share 40,373 positions before filtering. Bray and the 18-person Ashkenazi reference gave a [frequency correlation](outputs/frequency.tsv) of 0.9693 there. The earlier correlation of 0.8981 used a different set of 71,223 markers. The [duplicate screen](outputs/duplicate_audit.tsv) flagged no pairs at 5,000 markers outside the study intervals. A and B denote Behar and Bray. Each array has its own zero-based row numbers.

**Scoring.** The [screen records](outputs/screens.tsv) store the opportunity, discovery and check masks as hexadecimal bytes, with the first row in the least significant bit of the first byte. In the [discovery records](outputs/metrics.tsv), `d_` identifies discovery markers, `h_` reserved markers and `tv` transversions. Value and expected are observed and expected conflict counts. Joining [matches](outputs/matches.tsv) to windows by `test` recovers the exact interval. The [recurrence counts](outputs/recurrence.tsv) count a person only once per merged region, separately for full spans and short windows. The [original shuffles](outputs/shuffles.tsv) move whole check profiles. The [follow-up shuffles](outputs/halves.tsv) keep nearby discovery and check markers together within each half.

**Prediction and direct observation.** [Prediction scores](outputs/prediction.tsv) use the same eligible pool for the pair and both single relatives. The [gains](outputs/gain.tsv) are fractions. Multiply by 100 to read percentage points. The [historical comparisons](outputs/historical.tsv) measure the excess agreement between the top 1% selected by the pair and the medieval partners, relative to the whole eligible pool and comparison burials. The [direct gains](outputs/direct_gain.tsv) first center modern measurements within each source group. The `increment` rows compare selection by the pair with the mean of the two single selections. Both tables already use percentage points. Their 95% intervals resample chromosomes.

**Compatibility.** The [joint checks](outputs/compatibility.tsv) group all modern matches to the same exact interval. Columns beginning with `extra_` use positions where no overlapping medieval pair determined an allele. The [counts](outputs/compatibility_counts.tsv) distinguish insufficient coverage from conflicting genotypes. The check allows up to 1% opposing homozygotes, including at most one transversion, at a minimum of 50 jointly observed positions including ten transversions.
