# Reproducing the pooled survey

## Check the deposited results

Run `python3 -B verify.py` from this directory with Python 3.11 or later. The standard-library check reads the public tables in this checkout. It reconstructs the selections, enumerates the full comparison triangle, checks the three chromosome rotations, and tests the interval and family-disjoint ranking rules. It reconstructs the summaries and paths in a temporary directory for byte comparison. This check uses the saved measurements and their recorded digests. Repeating the search itself requires the public genotype inputs below.

## Sources and setup

The [input manifest](outputs/inputs.tsv) gives revisions, public accessions, sizes and SHA-256 digests. Use the [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) v66.p1 archive. Set `ANNO` to its 1240K annotation file and `AADR` to the directory containing the 2M compatibility index, marker map and compressed genotypes. Set `HIST` to the exact public historical panel described in the [historical extraction](../medieval_jewish_kinship/README.md). Its seven selected Tàrrega rows come from PRJEB107193. The other rows serve as an alignment check.

Set `METHOD` to a checkout of [adna-cross-site-kinship](https://github.com/dgoldman0/adna-cross-site-kinship/tree/8237f4d61e2418406ad21a812593b79d654d8999). Both Git histories must contain the recorded commits. The survey extracts the original functions with `git show` into ignored storage. Its wrappers record timing, additional identity checks, and descriptive results. The segment engine, thresholds, sampling seed and peer selection come from the pinned method.

For the source replay, use a fresh checkout with Git, curl, unzip and Poppler's `pdftotext`. Fetch the [Flanders](https://doi.org/10.1073/pnas.2406734121) and [Sint-Truiden](https://doi.org/10.1186/s13059-025-03580-z) supplements into the local work directory. Table S1 in each identifies the same burials under different laboratory identifiers. Tables S8 and S9 of the latter study give supplementary relatedness comparisons. Five more supplements cover [conflicting dates](outputs/dates.tsv). The original audit reused previously retrieved copies of the Southern Arc and Balkan tables.

```sh
mkdir -p work
curl -fL -o work/olv.pdf 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11228521.1/pnas.2406734121.sapp.pdf'
curl -fL -o work/sint.xlsx 'https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-025-03580-z/MediaObjects/13059_2025_3580_MOESM1_ESM.xlsx'
curl -fL -o work/poland.xlsx 'https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-023-03013-9/MediaObjects/13059_2023_3013_MOESM2_ESM.xlsx'
curl -fL -o work/viking.xlsx 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2688-8/MediaObjects/41586_2020_2688_MOESM3_ESM.xlsx'
curl -fL -o work/gobas.zip 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11352919.1/sciadv.adp8625_tables_s1_to_s12.zip'
curl -fL -o work/hungary.zip 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11654671.1/sciadv.adq5864_tables_s1_to_s10.zip'
curl -fL -o work/balkans.xlsx 'https://pmc-oa-opendata.s3.amazonaws.com/PMC10752003.1/NIHMS1944038-supplement-Data_S2.xlsx'
curl -fL -o work/arc.zip 'https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip'
unzip -p work/arc.zip ChalcolithicBronzeAge_SupplementaryDataTables.zip > work/tables.zip
unzip -p work/tables.zip 'DataS1(individuals.with.newly.reported.data).xlsx' > work/arc.xlsx
IND="$AADR/v66.p1_2M_compatibility.aadr.patch.PUB.ind"
python3 -B verify.py --sources "$METHOD" "$ANNO" "$IND"
```

## Rebuild on a compute host

Use a separate working copy for a fresh timing measurement. The first commands set up the public roster and frozen methods. The second group needs Linux, NumPy, SciPy, GCC, G++, Zstandard and a Python interpreter named by `PY`. [Export metadata](outputs/export.tsv) records the versions used here. The full archive files stay outside the study directory. All intermediate genotype data, compiled routines, checkpoints and logs go under `work/`.

```sh
python3 -B survey.py "$METHOD" --metadata "$ANNO" "$IND"
python3 -B sint.py
python3 -B dates.py
python3 -B benchmarking.py

export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$PWD/work"
nice -n 15 "$PY" -Bu assemble.py "$AADR" "$HIST"
"$PY" -Bu monitor.py "$AADR" --workers 15
nice -n 15 "$PY" -Bu publish.py
python3 -B summarize.py
python3 -B verify.py
```

The wrapper sets process niceness to 15 and checks the scanner every minute. The running log, alerts and exit status are in `work/scan.log`, `work/alerts` when needed and `work/exit`. Each completed block has a checksum. The measured run starts in a fresh directory. A restart in the same directory can reuse the matching moment array and validated blocks, changing the timing comparison. `publish.py` verifies that the checkpoint contents concatenate to the measured table, repeats the export from saved measurements, then compares the nine scanner tables byte for byte. File times, peak memory samples and elapsed seconds vary across runs.

## Reading the records

* [People](outputs/people.tsv) gives the archive mean year, the original date description and its interpreted limits. Negative years are BCE. The date gap calculation omits year zero. The selection uses the mean year, with a separate flag for inconsistent ranges. The reported date basis distinguishes direct dates, dates inferred through family and archaeological context. Archive site spellings determine site equality. Distances are great-circle distances between reported coordinates. Distances involving the Octagon at Ephesus lack coordinates. The [Tell Qarassa North excavation](https://doi.org/10.1038/s42003-022-03508-4) places both burials in southern Syria, far from the archive coordinates. We preserve those fields and omit those distances. The [Hungarian supplement](https://doi.org/10.1126/sciadv.adq5864) supplies a check of the two-site family and a local comparison in Tables S1, S6 and S7.
* [Quality records](../modern_placement/04_backward/outputs/quality.tsv) supply collection and library checks. The [quality rules](../modern_placement/04_backward/history.py) require passing release status, representation in both composition checks, a GC fraction from 0.45 to below 0.55, a mitochondrial match lower bound of at least 0.90 and X contamination upper bounds at most 0.05 when available. Missing estimates and release warnings travel with the sample. The scanner separately restricts damage-selected calls. Unresolved pairs remain in denominators.
* [Status](outputs/status.tsv) stores the upper triangle in people order. Each character pairs its row with the next person in sequence. Codes `l`, `d`, `p`, `i` and `u` mark low overlap, damage restriction, few peers, iteration limit and unstable prediction. Scored pairs use `t` for ordinary selection, `w` for entry only through the wider threshold and `s` for direct testing outside both. The wider count includes the ordinary count.
* [Evidence](outputs/evidence.tsv) retains controls, ordinary selections, joint and identity flags and historical comparison sets. [Spectrum](outputs/spectrum.tsv) includes all tested pairs, distinguishing a raw overlap of at least 12 cM from a joint call that also passed segment length, likelihood and allele checks. The raw total is the length of qualifying all-marker and transversion intersections. It is a screening statistic.
* [Starts](outputs/starts.tsv) stores all majority-supported starting positions for 12 cM windows as half-open ranges on a 0.01 cM grid. The last allowed start is 0.01 cM below the displayed right boundary. [Recurring pairs](outputs/recurring.tsv) gives the best priority window and, when present, the first window supported by both samplers. [Paths](outputs/paths.tsv) requires the same measured middle record on both legs. A triangle additionally requires a direct recurring comparison of the endpoints at that window. These coincidences concern positions on unphased chromosomes.
* [References](outputs/references.tsv) gives each comparison pair and the number of hundredths of a cM retained over 20 draws. Rank is (1 + number at least as large) / (1 + number of references). Family exclusions apply to inferred components in [families](outputs/families.tsv). The automatic rule requires the wider threshold, recurrence, at least 19 references and rank at most 0.05. The 50,000-pair sample precedes the screen. It is a comparison distribution, with possible unrecognized relatives.
* [Comparisons](outputs/comparisons.tsv) points to one-based line numbers including headers in the named source tables. The [registered comparisons](outputs/previous.tsv) and [archive controls](outputs/controls.tsv) precede the fit. The [earlier short intervals](outputs/earlier.tsv), [published Belgian comparisons](outputs/sint.tsv), [Polish and Las Gobas references](outputs/supplement.tsv) and [392-person comparison](outputs/window_comparison.tsv) are descriptive checks added after registration. Passing in the latter at the old window requires the exact earlier best start to lie in the current majority range. The short-interval check concerns the pair, since many original intervals fall below 12 cM.
* [Scaling](outputs/scaling.tsv) compares the scanner time only. Prediction error combines the three reported root mean square errors with the number of evaluated pairs as weights on squared errors. [Local errors](outputs/window_errors.tsv) use the separate sums of squared residuals for 10 cM regions with at least 30 observed markers. [Monitoring](outputs/monitor.tsv) gives machine load and sampled proportional memory of the scanner and workers, which accounts for shared pages. Sampling may miss brief peaks.
