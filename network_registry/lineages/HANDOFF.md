# Adding the Jewish lineage records to the portable collection

The [current source list](../sources.tsv) supplies the family and lineage tables to the shared collection. The [nine original rows](outputs/sources.tsv) preserve the paths used in the preview against catalog revision `2180d0e`. Use those names only to reproduce the preview. The primary and exploratory panels and their family files retain the digests in [bindings.tsv](outputs/bindings.tsv).

## Import contract

1. Use the nine lineage rows in the [current source list](../sources.tsv) alongside the seven family rows. Retain the existing study and Discovery sources. All nine destinations are tables under `context/jewish/`. Check the identities, assays, archive flags and counts against the existing roster and [study rules](README.md#sources-and-matching-rules).
2. Generate the two files named in `lineage_bindings.tsv` under `context/jewish/`. The [reference implementation](preview.py) in `companions` reproduces both files from the collected tables. Decode `flags` as JSON in each observation. Convert `..` to JSON null only in `branch`, `tree` and `version`. Preserve row order and all other fields as strings. Prepend the schema 1 lineage header with the appropriate panel digest, serialize with the registry encoder and check both output hashes. The registry can perform this step offline using only the collected data.
3. Keep the four-source regional mapping available to its current callers. For a five-source mapping, bind the Jewish main panel to the union through the reviewed membership file, using its SHA-256 and all 379 identities. Generate the mapping against the actual release. The [test mapping](outputs/preview.jsonl) applies only to the snapshot in [inputs.tsv](outputs/inputs.tsv). The exploratory file stays bound to its own panel.
4. Verify the five shared people against the identity register. The four regional sources have disjoint observations. The Jewish source repeats seven of those observations for I21116.AG, I26709.AG, I26753.AG, QED-7.SG and VEN015.AG. Require identical observation content and the same mapped person for a repeated source digest and observation ID. Keep both source origins. Preserve the hold on IRN23.TW and IRN25.TW with or without the family file. Count each observation once.

The [preview](outputs/preview_counts.tsv) gives **1,158 distinct records from 1,165 exports**. The same 763 people remain in the combined historical panel. The number with a reported label rises from 377 to 719, and the number with an unflagged label from 311 to 606. Missing calls count as records. The published family records, measured links and modern entries remain unchanged. Keep the Erfurt publication labels, selected intervals and overlap checks available for review outside the measured and family graphs.

## Run the checks

Run from this directory with the two sibling checkouts. The preview reads the saved collection and imports the Python files from catalog revision `2180d0e` and Discovery revision `b078a96` in a temporary directory. It tests the additive tables in memory. It leaves the registry and its current release untouched.

```sh
tool=../../../genetic-network-discovery
registry=../../../genetic-networks
python3 -B verify.py --sources
python3 -B preview.py --tool "$tool" --registry "$registry" --all
python3 -B ../family/verify.py --tool "$tool"
```

The full replay compared the grouped results for all 379 main and 763 combined starts against direct label lookups. It took 51 seconds and about 64 MiB of peak memory. It also checked both Jewish panels, the known Erfurt family, a hidden comparison, incorrect digests and conflicting observations. The placement replay reproduced 110 main and 112 exploratory extensions.

For an example search use a fresh output directory. The family evidence file supplies the reviewed relationships and birth ranges.

```sh
PYTHONPATH="$tool" python3 -B -m genetic_network.lineages \
  "$registry/current/jewish.jsonl" outputs/lineages.jsonl \
  --evidence ../family/outputs/pedigrees.jsonl \
  --start I13867.AG --system mt --out work/grave45
```

The standalone `python3 -B verify.py` uses the tracked extract and study files. To reproduce the extract, pass `--annotation` with the public AADR v66.p1 annotation file and `--supplement` with the original [Tàrrega supplement ZIP](https://www.mdpi.com/article/10.3390/genes17030358/s1). Both hashes must match. The same two options on [build.py](build.py) rebuild the source extract and companions. Without them the builder uses the reviewed extract. The preview command with `--save` regenerates the two local preview files.
