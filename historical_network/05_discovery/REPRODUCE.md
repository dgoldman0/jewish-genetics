# Reproducing the dated search

Run from `historical_network/05_discovery` in a full checkout. Python 3 with NumPy suffices for the compact checks. Regenerating the discovery results uses a Linux workstation, a C compiler available as `gcc` and the public matrix. The [input manifest](outputs/inputs.tsv) records the archived public genotype calls, map, quality records, panel definitions and the two implementations reused from the historical kinship project. The row marked `method` identifies the source of the Viking pilot rules by revision and digest. The rules are implemented locally, so the sibling checkout is optional.

## Verify the saved study

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B verify.py
python3 -B comparison/compare.py --check
python3 -B figure.py --check
```

The checks reconstruct the dated comparisons, technical controls, decision thresholds, omitted chromosomes, segment totals, exposure counts, partner eligibility, sign of the prediction gains, summaries, follow-up comparisons and figure source. The compact audit reads the saved fits. It cannot establish whether an unlisted pair triggered. For that check set `PUBLIC_CACHE` to the directory above the public matrix's relative path in the manifest. The full replay checks its SHA-256 digest, verifies marker order, site classes, map units and sample order, and regenerates the 11 numerical tables in a temporary directory.

```sh
nice -n 15 python3 -B verify.py --cache "$PUBLIC_CACHE"
```

The full check also compares direct counts with matrix products for 24 evenly spaced pairs on both marker sets in both runs. Technical controls use the original seven replicate pairs and archived rounded ratios. The replay repeats the Hvar search on a roster loaded without the earlier paths, retaining the common background calibration. The held chromosome stays out of the pair scores, segment fits and raw comparisons. The common reference constants still use all chromosomes.

## Use another public starting person

```sh
python3 -B backward.py --start I26752.AG
python3 -B backward.py --start I33886.TW:12
nice -n 15 python3 -B backward.py --start I33886.TW:12 --cache "$PUBLIC_CACHE"
```

Without a cache argument the commands count opportunities. These examples give 1,148 comparisons from Osijek and 1,341 from Hvar. With a cache argument the program also scores the pairs. Repeating `--start` combines people into one search. A colon followed by comma-separated chromosome numbers requests a second run omitting those chromosomes. In a combined run give every person a mask or leave every mask empty. Partners who are themselves starting people contribute their own masks to that pair. A search with no masks uses the full genome alone. Register new scientific comparisons before scoring. Size the run for the number of starts. This implementation holds per-chromosome counts for the starts against the panel in memory and was tested with 28 starts.

Each separate run writes into a fresh directory under `work/`. The `starts.tsv` file records the starting dates and any withheld chromosomes. A run without original paths has no opposite endpoint to predict. It produces a list of pairs with their own evidence. The [link table for this study](comparison/outputs/links.tsv) uses the same format. A row can have segment support, score support alone, a fitted result below threshold or an unfitted model in either column. A score-only result remains separate from a segment candidate. The [exposure table](outputs/exposure.tsv) records the number assessed at each step. For equal dates and two starts, the lexicographically earlier identifier gets the count. A date difference of zero conveys no order of descent.

## Compare the published estimates

The [exploratory plan](comparison/PLAN.md) and its [manifest](comparison/outputs/inputs.tsv) identify the public supplement from Wang et al. and the exact discovery outputs used by this comparison. To replay the spreadsheet extraction as well, retrieve the 13,256,620-byte archive from the recorded address.

```sh
mkdir -p work
curl -fL https://pmc-oa-opendata.s3.amazonaws.com/PMC11864967.1/41586_2024_8418_MOESM3_ESM.zip -o work/austria.zip
python3 -B comparison/compare.py --archive work/austria.zip --check
```

The reader opens the two workbooks in memory. Sheet A is Leobersdorf and sheet B is Mödling. Suffixes on library identifiers are removed for the join. Each [matched record](comparison/outputs/published.tsv) includes the original worksheet row numbers. Missing estimates are marked `NA`. The published tables cover different subsets of the comparisons. The aggregate between-site counts come from columns M and Q of worksheet D in the workbook named TableS3. The workbook's internal caption and archive name differ. We follow the file names and the archive's table guide.

## Study record

The [registration](DESIGN.md) and input hashes were fixed in local commit `4e5eaf5`. Commit `d8a920f` records the original results and the subsequent comparison plan. The original screen took 121.90 seconds on four low-priority workers and reached 7.87 GiB peak resident memory as reported by GNU time. The final replay took 133.12 seconds including the standalone Hvar search. It reproduced all 11 result tables byte for byte. From the Hvar burial alone, all 1,341 same-date or earlier pairs met the marker floor. The screen recovered exactly the two annotated relatives with and without chromosome 12. The complete public spreadsheet check took 6.92 seconds and reproduced seven tables. We checked the SVG against the data and inspected its rendered image.
