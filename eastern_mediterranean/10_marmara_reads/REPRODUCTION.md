# Reproducing the chromosome 18 read comparison

The [design](DESIGN.md) fixed the intervals, quality filters, controls and interpretation rule before extraction. We specified the [additional comparison of window locations](CONTROL_GRID.md) after the first two executions and before computing the additional controls. The [input register](outputs/inputs.tsv) identifies both decisions, earlier studies, marker files, primary archives, metadata and code by SHA-256. The two public samples, [I14820](outputs/I14820_files.tsv) and [I14844](outputs/I14844_files.tsv), have one nuclear capture library apiece. The [earlier study](../09_marmara_chr18/REPRODUCTION.md) describes verification of the Southern Arc workbook and the Allen Ancient DNA Resource (AADR) v66.p1 annotations. We used the two corresponding rows from those records.

Both [sample records](outputs/people.tsv) describe double-stranded, partially treated libraries and 1240k capture. Both passed the published quality assessment. We checked the v66.p1 annotation file and both rows again. Damage rates at the first nucleotide of reads overlapping targets are 10.3% for the woman and 10.1% for the infant. The respective mitochondrial consensus match intervals are 0.981–0.996 and 0.995–1.000. For the male infant, the reported 95% intervals for X-chromosome contamination are 0.4–0.8% by ANGSD and 0.4–0.7% by hapConX. These male-specific estimates are unavailable for the woman. These records characterize the samples. The comparison uses autosomal reads alone.

## Check the deposited results

From this directory in the research repository, use Python 3.11 or later. The first two commands need the earlier tracked sources and tables, and use the standard library and the checksum utility. The third also needs the Git history.

```sh
python3 -B verify.py
sha256sum --quiet -c CHECKSUMS.sha256
python3 -B verify.py --sources
```

The verifier checks file identities, sample records and quality summaries, reclassifies individual reads at the original conflicts, groups identical fragment endpoints and regenerates the molecule table. It recomputes the standardized rates for the five named intervals from the depth and distance strata, compares the totals across subdivisions, checks the controls and omitted blocks, recounts the opposing bases and reconstructs the registered decisions. The replay table records the second execution from the same chromosome counts. A full check of the count arrays themselves requires the alignments.

## Rebuild from the archives

Keep a separate copy of the deposited outputs for comparison. In a fresh checkout, run the following commands here to stage the earlier transfer routine, tests and reference records, and to exercise the offline tests.

```sh
python3 -B materials.py
python3 -B -c 'from fetch import register; register(); import unittest; unittest.main(module=None,argv=["unittest","test_study","test_transfer"])'
```

For a separate compute directory, copy the Python files, `counter.cpp`, `acquire.sh`, `work/source`, `outputs/inputs.tsv` and `outputs/people.tsv` with the same relative paths. These environment variables point to the public source material.

| Variable | Contents |
|---|---|
| `WOMAN` | [Zeytinliada reconstruction](../07_erfurt_zeytinliada/REPRODUCTION.md) working directory with `I14820.npy` |
| `INFANT` | [İznik reconstruction](../08_iznik_infant/REPRODUCTION.md) working directory with `I14844.npy` and `map.npz` |
| `FULL_SNP` | Complete AADR v66.p1 2M file named `v66.p1_2M_compatibility.aadr.patch.PUB.snp` |

The compute host used Python 3.13.18, NumPy 2.5.5, pysam 0.24.1 with samtools 1.24, GNU C++ 15.2.0 and aria2 1.37.0. The acquisition script uses Bash, flock and GNU time. Export the three variables above and, if needed, set `PYTHON` and `ARIA2C` to the executables.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
bash acquire.sh
for dest in outputs work/repeat
do
    nice -n 15 "${PYTHON:-python3}" -B offpanel.py "$INFANT/map.npz" "$FULL_SNP" --out "$dest"
done
```

Return the small tables from `outputs` and `work/repeat` to the checkout at the corresponding paths. Run the following checks against the deposited files.

```sh
python3 -B verify.py --compare work/repeat --sources
sha256sum --quiet -c CHECKSUMS.sha256
```

The acquisition step uses one file at a time with up to four HTTP connections to the European Nucleotide Archive (ENA). Keep any `.part` and `.part.aria2` files together and use the same command to resume. Each of the two alignments and its index must match the archived file size, ENA MD5 and prior SHA-256. The script releases each completed alignment and index after the corresponding count and read checks. The two sparse count arrays stay in the compute directory.

The four files total 1,888,052,274 bytes. Transfers on GEEKOM took 744 seconds in total, including resumed transfers. When individual lanes stalled, we let the active transfer save its progress and resume through the retry loop. We corrected a duplicate checksum field in the transfer wrapper and verified the completed first file in place. Counting took 4.72 seconds for the woman and 3.71 seconds for the infant, with peak memory of 2.24 GiB. The first pair of analyses took 4.74 and 4.77 seconds. Including the additional windows took 7.49 and 7.44 seconds per run at about 1.01 GiB peak. All 11 original tables matched across the four executions. All [13 final tables](outputs/replay.tsv) matched byte for byte across the two complete executions.

## Reading the evidence

### Panel checks and the individual molecules

Both alignments use GRCh37. The counter checks chromosome identities and lengths, coordinate order, library and read group identities, index totals and the absence of paired records among retained reads. For the primary count it excludes duplicate, secondary, supplementary, unmapped and failed reads, requires mapping and base qualities from 30 to 254, and removes the first and last five bases. The stricter count raises both lower bounds to 35, trims ten bases at each end and requires an unclipped, gapless alignment. An additional count uses primary reads whose entire aligned reference spans miss every panel coordinate.

Each count must reproduce the archived allele and other-base totals at all panel coordinates under the original filter. An independent Python implementation counts all four bases under all three filters in three 250,000-base windows per person. The [woman's](outputs/I14820_trace.tsv) and [infant's](outputs/I14844_trace.tsv) individual observations cover all ten original conflicts before filtering. Aligned endpoints are one-based and inclusive. End distances count bases between the observation and the respective molecule end, oriented by strand. Group numbers follow the header order recorded for [the woman](../07_erfurt_zeytinliada/outputs/I14820_groups.tsv) and [the infant](../08_iznik_infant/outputs/I14844_groups.tsv). We count each pair of endpoints once irrespective of strand and require unanimous support within each pair. The audit also reports read orientation, end distances, numbers of distinct starts, alignment shape, edit distance and qualities. The registered obstacle to continuity requires six or more supporting endpoint pairs in **each** person under the strict filter, both orientations per person and no contrary bases.

### Differences away from the panel

We remove every position in the complete chromosome 18 marker file. Genetic distances at the remaining positions come from linear interpolation between the original discovery grid markers, within the map only. We use half-open intervals in centimorgans (cM). The exterior includes map positions below 38.5 cM or at least 70 cM. This leaves one full 10.5 cM flank on each side of the original 49–59.5 cM interval.

At a position with read counts $a_i,b_i$ for each of the four bases and depths $n,m$, the chance that two reads drawn across people differ is $1-\sum_i a_i b_i/(nm)$. Within the woman the corresponding probability is $1-\sum_i a_i(a_i-1)/(n(n-1))$. We apply the same expression to the infant. The within-person draws use distinct reads. For transversions, we group A with G and C with T before counting differences. Each covered position has equal weight, including invariant positions. Rates are expressed per million positions.

The [between-person table](outputs/between.tsv) includes all positions with at least one read in each person. The [excess table](outputs/excess.tsv) requires at least two reads per person and uses the same positions for all three rates. Excess equals the between-person rate minus the average of the two within-person rates. The primary comparison, `delta`, subtracts the corresponding matched exterior excess from the focal excess. A negative result means fewer differences than expected relative to within-person variation. The two people can still have a positive excess in the interval itself.

The [strata](outputs/strata.tsv) contain counts and sums of per-position probabilities for each combination of two depths and distance to the nearest panel position. Depth bins numbered from zero represent 1, 2, 3–5, 6–9, 10–14 and at least 15 reads. Distance bins represent 1–10, 11–30, 31–60 and over 60 bases. Each exterior stratum mean receives the corresponding share of matched focal positions. We drop strata missing in the exterior from both sides and report unmatched counts. Columns beginning with `raw_` include all eligible focal positions. The `far30` analysis uses primary bases over 30 bases from any panel coordinate. The `separate` analysis uses fragments missing the panel in both specimens. The latter restriction can retain positions near the panel.

The [control windows](outputs/controls.tsv) have the same width as each lead and begin an integer number of those widths from its left edge. We require the entire control to lie in the mapped exterior. When scoring each control we remove its sites from the exterior before matching. The [omissions](outputs/leaveout.tsv) drop one 0.75 cM block at a time, then reweight the exterior to the remaining positions. The [decision table](outputs/outcomes.tsv) counts controls with a delta at least as low as the lead. It applies the direction rule separately to the two leads at the precision shown. The distance and fragment restrictions are sensitivity analyses.

The [opposing calls](outputs/opposing.tsv) use only sites where both people reach the stated depth and each person's reads agree internally on a different base. The denominator includes all sites meeting the depth requirement. For primary and strict rows the joint columns require that depth in both filters. For the two sensitivity rows the comparison is to the primary filter. The [positions](outputs/conflicts.tsv) are listed by filter at the lower depth threshold. The ten original panel conflicts are excluded from these tables.

### Effect of changing the control locations

The supplementary [quarter-cM windows](outputs/moving.tsv) include every original control and reproduce each corresponding delta, eligible count and matched count. Windows in the two flanks use the full exterior for depth and distance matching. The [summary](outputs/origins.tsv) reports the exterior, lower flank and upper flank separately. Its joint count requires a window to reach or exceed the agreement of the corresponding lead for both measures. All windows had usable positions. In each window fewer than 0.03% of eligible positions lacked a matched stratum. Every eligible position in both leads had a match under every read selection.
