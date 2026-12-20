# Reproducing the Balkan–Anatolian tests

## Audit of compact results

Run from this folder with Python 3.11 or later. The first command needs the standard library and this repository. The second also requires NumPy and SciPy, the two recorded method revisions and the public sources below. The second command rebuilds the input manifest and sample register, solves the coverage assignment again and repeats all 8,192 label exchanges.

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --method "$KINSHIP_REPO" --exchanges \
    --sources "$ANNO" "$ARC" "$BALKANS" "$EXTRA"
```

The audit checks the 390 pair identities, reference exclusions, 177 earlier search records, five control comparisons, full 12 cM votes, interval summaries, selected windows, 1,170 matched comparisons, assay checks, restricted set and replay digests. It regenerates the six [summary tables](summarize.py). Repeating the numerical scan requires the genotype panel.

The [manifest](outputs/inputs.tsv) binds the four designs, earlier results, method files, public archives, literature tables and deposited scripts. Set `KINSHIP_REPO` to a local checkout of [Ancient DNA Cross-Site Kinship](https://github.com/dgoldman0/adna-cross-site-kinship) with the revisions recorded there.

| Variable | Public source |
|---|---|
| `ANNO` | The [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) v66.p1 1240K public annotation file |
| `ARC` | [Southern Arc supplementary archive](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip), including individual and radiocarbon tables |
| `BALKANS` | [Olalde et al., Data S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10752003.1/NIHMS1944038-supplement-Data_S2.xlsx) |
| `EXTRA` | Directory containing [Antonio et al., supplement 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10827293.1/elife-79714-supp2.zip), [Zagorc et al., article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11600397.1/PMC11600397.1.xml) and [Zagorc et al., supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11600397.1/NIHMS2034174-supplement-Supplementary_Tables.xlsx) under their original names |

The [source register](outputs/people.tsv) gives the burial dates reported in the archive and in the publications. Historical inclusion used the earlier [quality rules](../02_historical_search/DESIGN.md) on GRCh37, including the archive pass, composition, contamination and damage restrictions. Among 49 primary people, 14 lack mitochondrial and damage estimates and seven carry warnings. The alternate capture record for Cedit is a second assay of one of the 49.

* At Hvar, Zagorc S2 row 47 identifies I34981 and I33810 as duplicate labels for the person at grave 19. The archive combines the relevant libraries. The source gives 300–500 CE for two of those libraries and the archive uses 300–400 CE.
* Separately, Zagorc S2 row 31 assigns S35092.Y1.E1.L1 to I34298. The archive includes it under I34299. Southern Arc S1 row 205 places Klakar I19561 at 3000–1 BCE. The archive lists a direct radiocarbon date of 1223–1273 CE. Both discrepancies remain open. The [restricted calculation](outputs/restricted.tsv) omits the two affected people from the targeted short search and reference pools. It conditions on the earlier selection.

## Rebuilding the measurements

Use a working copy with the deposited results preserved separately. Stage the public records and frozen method source locally.

```sh
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B sources.py "$ANNO" "$ARC" "$BALKANS" "$EXTRA"
```

Copy the Python files and `work/stage` to a fresh working directory on the compute host. Use the [historical work directory](../02_historical_search/REPRODUCTION.md) as `HISTORICAL`, containing `work/wide/panel.tsv`, `work/wide/panel.npz` and `work/pilot.snp`. For the [Cedit check](CEDIT.md), supply the full 2M compatibility SNP map, compressed TGENO archive, matching individual index and historical public matrix listed in the manifest. Only the allele frequency vector is read from the historical matrix. Stream the compressed archive with `zstdcat`. The workstation used Linux, Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1 and GCC/G++ 15.2.0.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/work"
nice -n 15 python3 -B scan.py "$HISTORICAL" --workers 4
nice -n 15 python3 -B direct.py "$HISTORICAL" --workers 4
nice -n 15 python3 -B context.py "$HISTORICAL" --workers 4
nice -n 15 python3 -B cedit.py "$HISTORICAL" "$FULL_SNP" "$ARCHIVE" "$INDEX" "$MATRIX"
nice -n 15 python3 -B quality.py "$HISTORICAL" --workers 4
```

The five commands took 6.9, 24.4, 14.1, 15.2 and 6.4 seconds respectively on the study workstation, including reverse calculations. Transfer only the output TSV files back to the working copy. Run `python3 -B summarize.py` and the audits above. The inputs for the matched analysis are ordered by identifier, with one assignment per comparison family. Differences in tie handling between solver versions can be detected by comparing [matches.tsv](outputs/matches.tsv).

## Reading the records

The [primary design](DESIGN.md) preceded the first scores. The [matched comparison](CONTEXT.md), [assay check](CEDIT.md) and [record exclusions](QUALITY.md) followed successive observations. They are exploratory. All four searches for an individual stretch reuse the same panel. The mixed reference takes 22 family representatives from each region. The two regional references take 45 each. Focal families are removed without replacement. The transversion search uses the mixed reference.

* [pairs.tsv](outputs/pairs.tsv) gives the number of stretches per search for every pair. [short.tsv](outputs/short.tsv) includes the positive controls, numbers of retained markers, occupied bins, total length and chromosome intervals. The interval fields use chromosome number, start in cM and end in cM. All intersections are continuous, with the upper endpoint excluded.
* In [summary.tsv](outputs/summary.tsv), `either8` requires a common 8 cM with at least one regional reference. `both8` requires the same 8 cM across all three all-marker searches. `all8` adds the transversion-only result. The same definitions apply to the [exchange counts](outputs/context.tsv).
* In [direct/pairs.tsv](outputs/direct/pairs.tsv), the original method classified 373 of the 390 as asymmetric across allele checks. The other 17 fell short of joint segment evidence. Only the five controls qualified for the [marker draws](outputs/direct/draws.tsv).
* [windows.tsv](outputs/windows.tsv), [focus.tsv](outputs/focus.tsv) and [cedit_windows.tsv](outputs/cedit_windows.tsv) report sums of marker log likelihood ratios before the path penalties. The two halves split at the midpoint. The complete search also considers flanking positions and empty bins. A positive local sum alone cannot establish a tract. The [assay results](outputs/cedit.tsv) retain the original shotgun rows for exact comparison.
