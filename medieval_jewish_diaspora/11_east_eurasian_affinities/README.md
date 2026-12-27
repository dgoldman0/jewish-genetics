# Which ancient populations share the East Eurasian signal in Ashkenazi genomes?

**Study 11 is prepared for analysis.** The public data support five comparisons across four ancient sampling regions. Burials near Lake Baikal and in Mongolia offer a comparison around 3000–2501 BCE. All 15 people in that narrower comparison have direct radiocarbon dates. Six of the eight Baikal dates carry calibration warnings. Coverage establishes which comparisons we can attempt. The direction and size of any affinity remain unknown.

[Study 08](../08_silk_road_af_calibration/README.md) found at least one unusually East Asian–shifted stretch of DNA in 150 of 272 Ashkenazi participants and 3 of 100 European controls. It also found enrichment in one medieval Erfurt group. [Study 05](../05_eastern_routes/README.md) showed that two eastern European references could account for the average difference between the Erfurt groups. Both observations can hold if people in eastern Europe already carried the signal. Here we ask which ancient samples resemble the particular stretches of DNA that recur in living Ashkenazim. A route into Europe remains a separate question.

## What the public data allow

Replaying the genome-wide selection reproduced all 372 modern participant summaries and every modern field in the 60 previously exported rows. The [complete list](outputs/windows.tsv) contains 78 windows on 21 chromosomes. In 44 windows at least two Ashkenazi participants reached the threshold. The 34 single-person observations remain available for inspection. Of the 44 recurrent windows, 42 have enough additional typed transversions to compare carriers with other participants. These markers were absent from discovery and can still be genetically correlated with the discovery markers.

The [historical inventory](outputs/groups.tsv) contains 4,948 people in 18 groups, including 514 people in the four main regions. Among 61 northern Chinese capture samples passing the archive and relationship filters, 60 permit only transversions, a class of DNA changes less sensitive to ancient DNA damage. We use these markers in every main comparison. We compare people tested with the same laboratory method during overlapping periods.

| Ancient regions, in order | Overlap of estimated burial dates | People | Windows | Chromosomes | Narrower period with sufficient coverage |
|---|---|---:|---:|---:|---|
| Amur and Primorye / northern China | 7759–3675 BCE | 23 / 6 | 34 | 17 | None |
| Baikal / Mongolia | 2912–1664 BCE | 17 / 10 | 42 | 19 | 3000–2501 BCE |
| Baikal / northern China | 2900–1664 BCE | 17 / 11 | 34 | 17 | 2500–2001 BCE |
| Mongolia / northern China | 2900–1055 BCE | 47 / 17 | 38 | 18 | 1500–1001 BCE |
| Mongolia / northern China | 799 BCE–327 CE | 56 / 29 | 42 | 19 | 1000–501 BCE |

The counts describe the broad comparisons. The last column gives the fixed 500-year interval containing the narrower subset. [All ten narrower checks](outputs/date_checks.tsv) include counts by person, site and marker coverage. Baikal and Mongolia share 37 usable windows across 18 chromosomes in their narrower subset. The two regions are represented by three and two publications respectively. Their publication sets are disjoint, so study-specific effects remain possible.

The [date review list](outputs/date_review.tsv) identifies 196 people from 12 sources in the five broad comparisons. The catalog flags 42 of their dating records, including 14 of 17 at Baikal. Six of the eight Baikal records in the narrower period mention reservoir corrections or calibration curves. Removing all six would leave two people, below even the narrower minimum of three. These warnings call for review of the published dates before scoring. They do not by themselves establish dating errors.

In the three later comparisons involving northern China, one publication supplies every northern Chinese participant. In the early Amur comparison, only two people on one side and one on the other fall in the same 500-year interval. The three comparisons during 3000–1001 BCE use different periods and samples. They cannot establish a simultaneous three-way ranking. No main comparison reaches the coverage threshold in 400–1249 CE or in the independent shotgun sequencing data.

The [analysis plan](DESIGN.md) specifies the tests and decision criteria before regional scoring. Source-level verification of the ancient samples, allele alignment, calibration, regional estimates and medieval comparisons remain to be done.

## Reproduction

The [input manifest](outputs/inputs.tsv) gives public source identifiers, sizes and SHA-256 checksums. The compact audit requires Python 3.11 or later and the two earlier studies in this checkout. From this folder run

```sh
python3 -B verify.py
```

Add `--release "$RELEASE"` to rebuild the four enrollment tables and the date review list from the pinned genetic-networks release. The compact audit validates table identity, discovery ranks, comparison membership and coverage decisions. Recomputing the underlying marker counts requires the public source files below.

- `RELEASE` points to the genetic-networks release whose identifier begins with `0974284a`. It includes the merged historical profiles and burial date corrections.
- `AADR` holds the Allen Ancient DNA Resource v66.p1 GRCh37 marker, individual, annotation and compressed genotype files listed in the manifest.
- `CACHE` holds the three Study 08 reference, Gladstein–Hammer and 1000 Genomes caches. The replay uses their common map, marker masks, European frequencies and public modern genotypes.
- `BUNDLE` holds the 43-panel Track B call matrix, roster, marker list and merge manifest from Study 66 of adna-cross-site-kinship.

Use a fresh work directory and an environment with NumPy, SciPy and the `zstd` command. The full replay and coverage check took 11–15 and 5–6 seconds respectively on the study workstation with local inputs. Peak memory was 4.2 GiB during the coverage check.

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

The [eligibility counts](outputs/flow.tsv) reconcile the full catalog with the [selected roster](outputs/roster.tsv). The [guard list](outputs/guarded.tsv) records samples restricted to transversions. The [modern coverage table](outputs/availability.tsv) and [full comparison table](outputs/contrasts.tsv) preserve every failure. The [checksums](outputs/checksums.tsv) cover all eleven tables, including the [metadata sources](outputs/sources.tsv). Individual modern window assignments remain in the untracked work directory.
