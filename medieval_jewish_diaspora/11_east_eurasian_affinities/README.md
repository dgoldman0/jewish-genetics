# Which ancient populations share the East Eurasian signal in Ashkenazi genomes?

**Study 11 is registered and prepared for analysis.** After blind duplicate pruning, archive kinship filtering, autosomal call gating, and date-precision checks, the public data support four primary comparisons across three ancient sampling regions (Baikal, Mongolia, and Shandong in northern China), alongside four east–west Mongolian sensitivity comparisons. Burials near Lake Baikal and in western Mongolia offer a tightly dated `3000–2501 BCE` bin of 13 directly dated individuals, six of whom (all at Baikal) carry calibration warnings, and burials in Mongolia and Shandong share a directly dated `1500–1001 BCE` bin. Coverage establishes which comparisons can be attempted; the direction and size of any affinity remain blind.

[Study 08](../08_silk_road_af_calibration/README.md) found at least one unusually East Asian–shifted stretch of DNA in 150 of 272 Ashkenazi participants and 3 of 100 European controls, and also found enrichment in one medieval Erfurt group. [Study 05](../05_eastern_routes/README.md) showed that two eastern European references could account for the average difference between the Erfurt groups. Both observations can hold if medieval eastern Europeans already carried the signal. Here we ask which ancient samples resemble the particular stretches of DNA that recur in living Ashkenazim; the route into Europe remains a separate question.

## What the public data allow

Replaying the genome-wide selection reproduced all 372 modern participant summaries and every modern field in the 60 previously exported rows. The [complete list](outputs/windows.tsv) contains 78 windows on 21 chromosomes, including 44 windows where at least two Ashkenazi participants reached the threshold and 34 single-person observations kept descriptive. Of the 44 recurrent windows, 42 hold at least ten additional typed transversions outside the discovery set (spanning 19 chromosomes). These reserve markers remain genetically correlated with the discovery markers.

The [historical inventory](outputs/groups.tsv) contains 4,948 people in 18 groups from 16 of 43 catalog panels, including 514 people in the four primary regions. Before checking regional coverage, [enrollment](prepare.py) and [the coverage audit](availability.py) exclude archive-linked burials, 16 records with the archive suffix `-Dup` and one possible duplicate identified by a shared direct radiocarbon date, 80 secondary members of `AADR` family components up to 2.5 degrees (keeping one representative per component within each assay), and 253 records with fewer than 50,000 autosomal calls on the 1,145,078-marker grid ([low_coverage.tsv](outputs/low_coverage.tsv)). Among the 55 northern Chinese capture samples passing these filters, 54 permit transversions only ([guarded.tsv](outputs/guarded.tsv)), and every qualifying capture participant comes from **Shandong province** (`LiuFuNatComm2025`). We therefore use transversions in every primary comparison, match laboratory assay, and require at least ten eligible windows on at least eight chromosomes.

The [autosomal identity check](../../network_registry/review/README.md#the-two-at-590b-records) weighs against identifying IAG001.AG and I12978.AG as the same person. They share the skeletal code AT-590B and the laboratory date GrM-12984. The original enrollment retains its precautionary exclusion of IAG001.AG. The two records cannot supply independent dates without clarification.

| Ancient regions, in order | Actual retained overlap (A span / B span) | People | Windows | Chromosomes | Narrower `<= 500`-yr bin with sufficient coverage |
|---|---|---:|---:|---:|---|
| Baikal / Mongolia | 2800–1682 BCE (2800–1664 / 2872–1682) | 17 / 8 | 42 | 19 | 3000–2501 BCE (`8 / 5`, `37` win, `18` chr) |
| Baikal / northern China (Shandong) | 2800–2350 BCE (2800–1664 / 2900–2350) | 17 / 8 | 33 | 17 | None |
| Mongolia / northern China (Shandong) | 2438–1060 BCE (2872–1060 / 2438–1055) | 45 / 13 | 37 | 18 | 1500–1001 BCE (`35 / 6`, `30` win, `16` chr) |
| Mongolia / northern China (Shandong) | 794 BCE–8 CE (794 BCE–327 CE / 799 BCE–8 CE) | 51 / 28 | 42 | 19 | None |

Only four of 24 primary capture transversion comparisons qualify. `Amur_Primorye / Northern_China` before 3000 BCE drops to four northern Chinese burials once two sparse (`27k–29k`-call) burials are removed, and it also lacked any shared 500-year bin. `Baikal / Mongolia` (`3000–1001 BCE`) is the sole primary comparison qualifying on all markers, and no primary shotgun comparison reaches threshold.

Two structural features motivate the registered adjustments and sensitivity strata. First, all eight Mongolian burials in `Baikal / Mongolia` (`3000–1001 BCE`, five in `3000–2501 BCE`) belong to Western Mongolian Bronze Age groups (`Afanasievo`, `Chemurchek`, `Ulgii`, `Munkhkhairkhan`) carrying substantial West Eurasian steppe ancestry. In `1000 BCE–399 CE`, Mongolia likewise pools West-Eurasian-admixed `Sagly` and western `Xiongnu` burials with eastern `SlabGrave` burials. To separate East–West dilution from regional affinity, [the analysis plan](DESIGN.md) takes a two-axis adjusted contrast (removing modern East Asian and European deviations from the Ashkenazi baseline) as the primary statistic. It also registers four qualifying sensitivity comparisons splitting Mongolia geographically at 105° E: `Mongolia_East / Northern_China` (`1000 BCE–399 CE`, `16 / 28` people, `42` windows on `19` chromosomes) and `Mongolia_East / Mongolia_West` across three periods from 3000 BCE through 1249 CE (`40–42` windows on `18–19` chromosomes, with five qualifying `<= 500`-year bins sharing 1–2 publications across sides).

Second, requiring a reported burial date range width of at most 500 years inside [all 16 narrower date checks](outputs/date_checks.tsv) excludes 23 contextual Shandong burials dated only to `1550 BCE–450 CE` (a 2,000-year range) and five Longshan burials dated to `2650–2050 BCE`. This leaves two primary narrow bins (`Baikal / Mongolia` `3000–2501 BCE` and `Mongolia / Northern_China` `1500–1001 BCE`) plus five `Mongolia_East / Mongolia_West` bins. The [date review list](outputs/date_review.tsv) covers all 199 unique people across the four primary and four sensitivity capture comparisons (`155` people and `40` archive warnings in the four primary comparisons; `199` people and `49` warnings combined, across 9 publications). In `Baikal / Mongolia`, six of the eight Baikal burials in `3000–2501 BCE` carry reservoir or calibration warnings; removing all flagged dates would leave three Baikal individuals in the broad comparison and two in the narrow bin, both below minimum thresholds. In all three primary comparisons involving northern China, `LiuFuNatComm2025` supplies every northern Chinese burial, leaving laboratory and regional effects inseparable there.

A blind marker-overlap audit of the independent public `Bray_467` Ashkenazi cohort (`95,988` AADR-matched SNPs) shows that intersecting `Bray_467` with `GH_272`'s reserve markers yields at least ten transversions in only `5/44` recurrent windows, whereas `Bray` transversions outside `GH_272`'s discovery grid cover `38/44` recurrent windows (median `21`). [The analysis plan](DESIGN.md) therefore specifies a disjoint discovery-and-scoring partition on `Bray_467`'s own markers rather than the sparse `Bray ∩ GH_reserve` intersection, alongside split-half ancient-donor power calibration and a discovery-matched broad-sharing control. Source verification, allele alignment, calibration, regional scoring, and medieval comparisons remain pending.

## Reproduction

The [input manifest](outputs/inputs.tsv) records public source identifiers, sizes, and SHA-256 checksums. The offline audit requires Python 3.11 or later and the two earlier studies in this checkout. From this folder run

```sh
python3 -B verify.py
```

Add `--release "$RELEASE"` to rebuild the enrollment tables and date review list from the pinned genetic-networks release. The audit validates table identity, discovery ranks, deduplication and kinship pruning, comparison membership, retained date spans, and coverage decisions. Recomputing the underlying marker counts requires the four public inputs below.

- `RELEASE` points to the genetic-networks release whose identifier begins with `0974284a`. It includes the merged historical profiles and burial date corrections.
- `AADR` holds the Allen Ancient DNA Resource v66.p1 GRCh37 marker, individual, annotation, and compressed genotype files listed in the manifest.
- `CACHE` holds the three Study 08 reference, Gladstein–Hammer, and 1000 Genomes caches.
- `BUNDLE` holds the 43-panel Track B call matrix, roster, marker list, and merge manifest from Study 66 of `adna-cross-site-kinship`.

Use a fresh work directory and an environment with NumPy, SciPy, and `zstd`. The full replay and coverage check took roughly 6 and 11 seconds respectively on the study workstation with local inputs.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
RUN=$(mktemp -d work/prep.XXXXXXXX)
nice -n 15 python3 -B restore_windows.py --aadr "$AADR" --cache "$CACHE" --out "$RUN/modern"
python3 -B prepare.py --release "$RELEASE" --windows "$RUN/modern/windows.tsv" --out "$RUN/tables"
cp "$RUN/modern/windows.tsv" "$RUN/tables/"
nice -n 15 python3 -B availability.py --cache "$CACHE" --bundle "$BUNDLE" \
  --selection "$RUN/modern/selection.npz" --tables "$RUN/tables" --out "$RUN/tables"
python3 -B review_dates.py --release "$RELEASE" --tables "$RUN/tables" --out "$RUN/tables"
python3 -B verify.py --tables "$RUN/tables" --release "$RELEASE"
```

The [eligibility counts](outputs/flow.tsv) reconcile the full catalog with the [selected roster](outputs/roster.tsv). The [guard list](outputs/guarded.tsv) records samples restricted to transversions, and [low_coverage.tsv](outputs/low_coverage.tsv) records burials below 50,000 autosomal calls. The [modern coverage table](outputs/availability.tsv), [full comparison table](outputs/contrasts.tsv), and [narrower date checks](outputs/date_checks.tsv) preserve every failure. The [checksums](outputs/checksums.tsv) cover all twelve tables, including the [metadata sources](outputs/sources.tsv). Individual modern window assignments remain in the untracked work directory.
