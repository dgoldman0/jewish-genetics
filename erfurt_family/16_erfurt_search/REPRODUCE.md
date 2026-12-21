# Reproducing the Erfurt parental search

## Compact audit

From this directory use Python 3.11 or later. The base command needs only the study files and Python's standard library. It checks the inventory, source and control counts, both parental scores, the 199 matched draws per mode, every passing window, the parent-of-origin calls, both direct partitions and the network intersections. It also rebuilds the four summary tables.

```sh
python3 -B verify.py
python3 -B verify.py --sources
```

The second command rebuilds the [input list](outputs/inputs.tsv) from the local Git objects and the archived portable network. It needs the sibling adna-cross-site-kinship checkout at revision b635c50d in its history and the genetic-networks release e4fd8a02 in its releases directory. [stage.py](stage.py) gives the full identifiers. The original [design](DESIGN.md) and the 76 input digests were committed at 323eef0 before scoring. The [assay and reference checks](DIAGNOSTICS.md) and [overlap analysis](OVERLAPS.md) followed inspection of the main results.

## Compute replay

Stage in a clean copy of this study. The staging command compares the regenerated inventory with the registered one before creating a fresh work/refs directory. It uses the pinned public source objects from the three local repositories. The compute machine needs only this study and the staged files.

```sh
python3 -B stage.py
```

Set the following variables to verified public inputs. [data.py](data.py) checks every file size and SHA-256 before scoring. The historical grid uses the complete marker digest recorded by [Study 15](../15_erfurt_transmissions/REPRODUCE.md).

| Variable | Contents |
|---|---|
| PYTHON | Python with NumPy and h5py. The recorded versions were 3.11.18, 2.4.6 and 3.16.0. |
| PUBLIC | Root of the public historical cache containing the packed matrix and 22 HDF5 files at the manifest paths and the v66.p1 marker file under shared_public |
| ANNO | Public Allen Ancient DNA Resource v66.p1 annotation file |
| PACIFIC | Pacific matrix pacific.npz from the [public two-island study](https://github.com/dgoldman0/adna-cross-site-kinship/tree/b635c50dd701cfe0c7a046ebed950dd675471ff4/02_pacific/adaptive) |
| MODERN | Directory with the frozen AA.npz and BB.npz aligned arrays from [Study 4](../../modern_placement/04_backward/REPRODUCE.md) |
| RESERVED | The archived reserved.npz containing the [two marker partitions](../../historical_network/06_replay/REPRODUCE.md) |
| PRODUCTS | Directory containing all 22 A_*.npy files from the [Erfurt transmission study](../15_erfurt_transmissions/REPRODUCE.md) |

Use Bash on the compute host with fresh trial names. Each process uses one low-priority CPU thread. The diagnostics read the primary trial from the same working directory. The final command compares every generated table with the archived results.

```bash
export PYTHON
args=(--public "$PUBLIC" --annotation "$ANNO" --pacific "$PACIFIC"
      --modern "$MODERN" --reserved "$RESERVED" --products "$PRODUCTS")
bash run.sh scan_one "${args[@]}"
bash run.sh checks_one "${args[@]}" --diagnostics work/scan_one
bash run.sh links_one "${args[@]}" --overlaps work/scan_one
"$PYTHON" -B verify.py --replay work/scan_one work/checks_one work/links_one
```

The [recorded times](outputs/timing.tsv) include source hashing, loading and saving the numerical tables. They exclude interpreter startup, staging, transport, summary generation and final verification. On GEEKOM the main search and direct checks took 52.82 and 50.94 seconds. The reference and assay checks added about 24 seconds and the overlap check about six seconds. Peak resident memory was 2.45 GiB. Both runs of each analysis produced identical tables. The repeat of the primary run uses an equivalent physical index lookup to avoid recreating a full array per follow-up. All trials start from prepared public data. No read acquisition, imputation or reconstruction time is included.

The [summary script](summarize.py) combines the three trial directories in the order used above and writes the derived tables and file inventory. Run it only in a separate study copy containing the input manifest and timing record in an otherwise empty outputs directory. The timing record is specific to the archived runs. The verification command is sufficient to check a fresh replay against them.

## Reading the outputs

- [Historical identities](outputs/historical.tsv), [allele checks](outputs/polarity.tsv) and [coordinates](outputs/alignment.tsv) document inclusion, map, direct and imputed assay aliases, quality flags and marker alignment. The four shared Jewish and Mediterranean records count once. The Pacific source's assay field contains identifiers, so its assay and library quality come from the public archive. The original eligibility rules excluded eight provisional Pacific assessments, one also flagged for contamination. Missing contamination estimates remain explicit. The arrays retain the [earlier duplicate audit](../../modern_placement/03_blind/outputs/duplicate_audit.tsv) and cohort order.
- [Coverage](outputs/breadth.tsv), [whole-genome scores](outputs/genome.tsv), [individual opportunities](outputs/opportunities.tsv) and [local passes](outputs/passes.tsv) give the screening denominators. The primary sample corresponds to 375 Jewish panel targets, eight further Mediterranean people and 112 Pacific people, plus the two public modern cohorts. The 23 imputed comparisons repeat a subset of the historical targets. Each mode has its own maximum across both parental copies. The best evaluable window in the individual inventory can fail the transversion test. A merged span counts overlapping passes in one person and mode. It does not estimate segment length.
- [Matched draws](outputs/draws.tsv) record the observation in row zero of each mode and the exchanges in rows 1–199. The [review table](outputs/background.tsv) uses the 190th ordered maximum. The local maxima include passing halves only. A zero denotes no qualifying intersection. Genome-wide ranking uses the lesser of the full and transversion scores. The two marker sets overlap. The reported omissions are the lowest score after dropping a chromosome. The [sensitivity comparison](outputs/sensitivity.tsv) retains the originally flagged rows alongside the common marker filter. The [independent sums](outputs/score_check.tsv) use explicit peer arrays at 108 selected score components.
- [Coverage trials](outputs/simulations.tsv) simulate a complete transmitted copy across the typed sites of eight targets per mode and side. Each target contributes 813 overlapping windows. A direct observation samples the inserted copy or the recorded allele with equal probability. A diploid target retains one randomly sampled allele per position and receives the test copy as its other allele. The local recovery count requires the two half scores. Directional recovery additionally requires the vote counts and signs. The [totals](outputs/recovery.tsv) measure feasibility conditional on this artificial input and these eight masks. They give neither population power nor an error rate in unrelated people.
- [Historical tests](outputs/historical_tests.tsv) combine [two direct checks](outputs/direct_tests.tsv) with [parental contrasts](outputs/contrasts.tsv). A direct vote records one allele. A diploid vote requires a homozygote. The raw counts include sites without two informative peers. The excess and decision use only sites with peers, so their denominators can be smaller. A direct mismatch can come from the target's other chromosome. An opposing high-confidence homozygote conflicts with a continuous copy at the stated genotypes. The [screen summary](outputs/screen.tsv) distinguishes new windows, previous intervals, the sister and the control. Each direct check requires 30 observations and six transversions inside, 300 and 60 outside, a mismatch rate under 90% of its background across all sites and a lower mismatch rate on transversions. The two sets use disjoint positions. Neither supplies new sequencing.
- Earlier intervals use the line number with header in the [archived segment file](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv). Of 44 [prior nominations](outputs/prior.tsv), 35 have the exact eligible imputation record. The remaining nine include lower-quality and alternate records, three of them for grave 41. The [boundary checks](outputs/boundary_pairs.tsv) inspect that woman's earlier chromosome 8 record separately. The [site counts](outputs/boundary_votes.tsv) include both captures and [direct mother–son differences](outputs/unimputed.tsv) separate positions inside and outside the entire imputation grid.
- [Earlier modern entries](outputs/entry_tests.tsv) refer to the 17 modern pairs previously matching the boy. The [later network intersections](outputs/linked.tsv) instead start at other historical people. The paired tests use all mutually typed positions within each pair. The joint test uses only the smaller intersection across all four. The [chromosome 6 counts](outputs/common_span.tsv) include all 36 pairs among nine imputed Erfurt-ME people. The separate [stored haplotype table](outputs/strings.tsv) counts disagreements on each of the two imputed strings without choosing a new strand at each site. This check is sensitive to statistical phase errors.
