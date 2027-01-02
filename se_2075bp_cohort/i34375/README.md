# I34375 and the medieval Jewish communities

The [family comparison](RESULTS.md) asks whether a man from the Akbari
cohort shared an unusual amount of genetic material with a particular
medieval family. His matches span several families. A stretch he shared
with a person from Norwich offers the clearest opportunity to trace the
same genetic variants in modern samples.

The [Norwich follow-up](norwich/README.md) examines which Tàrrega
individual fits that segment and how far the shared alleles extend.

## Evidence

The [initial design](DESIGN.md) defines the family comparisons and the
test of a shared chromosome copy. The [additional tests](SECONDARY.md)
specify which intervals the first modern comparisons selected for replication
and how to check the sensitivity of the read evidence.

The [capture intake](https://github.com/dgoldman0/adna-cross-site-kinship/blob/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k/README.md) identifies the source of the observed
genotypes. The [Jewish genetics study](https://github.com/dgoldman0/jewish-genetics/tree/fbeca6c5d0f42526ccec76ce11f03be67660f30d/se_2075bp_cohort)
selected I34375 and reported the original matches. The [roster](outputs/people.tsv)
joins observed and imputed assays by master identifier. It keeps the
cleaned Norwich calls and one assay for I14852. The [inputs](outputs/inputs.tsv)
identify the reference collection, genotype bundle, fitted model, studies,
reads and public genotype panels by SHA-256. All physical coordinates are
on GRCh37. The [interval table](outputs/windows.tsv) gives inclusive bounds
and genetic lengths on the medieval map. The [source history](source_history.tsv)
identifies the original designs and analysis in the cross-site study
repository. The general capture panel and joint screen remain there.

## Reproduction

Run `python3 -BS verify.py` here for the offline checks. They verify the
[table hashes](outputs/checksums.tsv) and original intake digests, then
check coverage, thresholds, controls, segment totals, family comparisons
and modern counts. Export `AKBARI` for a byte comparison with the
source files. Run `python3 -BS norwich/verify.py` for the follow-up. Run `python3 -B figure.py` with Matplotlib to redraw
the comparison from the tables.

For the full calculation, start with the [capture panel](https://github.com/dgoldman0/adna-cross-site-kinship/blob/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k/README.md#reproduction)
under `$AKBARI/work/full/capture_panel`. Export the following variables as
absolute paths.

| Variable | Required material |
|---|---|
| `AKBARI` | The [Akbari intake directory](https://github.com/dgoldman0/adna-cross-site-kinship/tree/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k/) with its original tables and joint screen |
| `REGISTRY` | Genetic Networks with the collection and genotype bundle listed in the input table |
| `DISCOVERY` | [Discovery source](https://github.com/dgoldman0/genetic-network-discovery/tree/c8ce6a219d297095e39413d5c6535008dccb0912) with Discovery 0.10.0, Genetic Kinship 0.2.7 and Adaptive Kinship 0.6.0 |
| `JEWISH` | [Jewish genetics checkout](https://github.com/dgoldman0/jewish-genetics/tree/fbeca6c5d0f42526ccec76ce11f03be67660f30d) with its public derived calls, aligned and indexed [I34375 reads](https://www.ebi.ac.uk/ena/browser/view/ERR16127932), imputation files and modern panels |

The public data caches and Python environments are separate from the
source checkouts. The script uses `.venv_toolkit` and `.venv_study3`
under `JEWISH`. The diploid analysis used Python 3.11.18, NumPy 2.4.6,
h5py 3.16.0, Numba 0.68.1 and pysam 0.24.1. The [read extraction](reads.sh)
uses aria2c, sam-dump and samtools to retrieve and check four public
[Erfurt runs](https://www.ebi.ac.uk/ena/browser/view/PRJEB53475).

Run `bash reproduce.sh all` in a fresh study directory. The default
[rebuild](rebuild.py) recreates the observed panel and its fit in
`work/sweep`. To reuse the original sweep, set `SWEEP` to the directory
containing `bundle_full_mj` and `fit_full_mj`. The [run settings](outputs/stage2.tsv)
include the hashes of those files. Set `KINSHIP_DIR` to a fresh destination
for each kinship run. Results go to `work/results`. The collection step
checks those tables independently of the tracked copy. Compare the two
sets of hashes to identify differences. The numerical functions used from
the medieval study have separate [source checks](diploid.py) because
other passages of the source files can differ between checkouts.

The [simulation](test_models.py) tests nine ways in which three people
can share chromosome copies. It also tests allele reversal and marker
spacing. For one pair on every chromosome the [unphased calculation](diploid.py)
checks its probabilities against the upstream calculation. The maximum
absolute difference was below 10⁻¹⁰ on every [chromosome](outputs/markers.tsv).
The rebuilt panel, marker map, roster, fit and kinship summary matched
the original run byte for byte. No graph or registry entries change.
