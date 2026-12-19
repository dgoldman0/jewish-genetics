# Reproducing the two-round search

Run the following commands from `modern_placement/02_snowball` in the repository. The compact audit uses Python 3 and NumPy. It checks the repository inputs, reconstructs the intervals, tests expansion with synthetic genotypes, checks the candidate thresholds and eligibility masks, and rebuilds the summaries, shuffles and figure in a temporary directory.

```sh
python3 -B verify.py
```

The full audit also requires h5py and a directory holding the public data products named in [the registered input manifest](outputs/inputs.tsv). Set `PUBLIC_CACHE` to that directory. The scoring run reads the original public imputation and array files and the packed historical matrix. The manifest gives the relative path, public release or study, size and SHA-256 digest of every file. The [context manifest](outputs/context_inputs.tsv) separately identifies the subsequent archive checks and transcribed maternal summaries. The latter digest covers the transcription. The [source links and locators](maternal_sources.tsv) identify the literature behind each row.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B verify.py --cache "$PUBLIC_CACHE"
```

On one low-priority worker with NumPy 2.4.6, the full audit took 7.19 seconds with 1.76 GiB peak resident memory. All 44 registered inputs and 11 context inputs passed their hash checks. The replay reproduced all score tables, derived tables and the SVG source byte for byte. We also inspected the rendered figure. The compact audit ran with NumPy 2.3.3.

To regenerate the records in place, run the following sequence with the same environment.

```sh
nice -n 15 python3 -B run.py "$PUBLIC_CACHE"
python3 -B summarize.py
python3 -B figure.py
python3 -B verify.py
```

## Reading a path

* [Starts](outputs/starts.tsv) use inclusive GRCh37 coordinates. The prefixes F, B and T represent medieval pairs, modern pairs and joint Tàrrega–modern starts. Q07 is a four-person modern start. The two B intervals ending in `core` serve as selected checks. Modern IDs use the zero-based [public panel index](../../medieval_jewish_diaspora/04_sepharad_segments/outputs/people.tsv) prefixed with M.
* [Population](outputs/population.tsv) gives the order for all compact masks. Rows 1–325 are modern, 326–356 medieval and 357–684 later. [Quality records](outputs/quality.tsv) reproduce the source assessments and available technical fields. The review column flags missing information and release notes, including informational entries. The [alignment records](outputs/alignment.tsv) check concordance of imputed homozygotes with observed genotypes. The 97,897 reserved modern positions matched the archived array exactly before interval filters.
* [Template counts](outputs/templates.tsv) distinguish jointly called, conflicting and resolved positions. The parents column counts distinct people whose proposed second search was retained for at least one candidate. [Paths](outputs/paths.tsv) includes discovery passes, second searches and the selected recovery checks. The prefixes `d_` and `h_` indicate discovery and held markers. The `base_` columns always use the original partners alone. Transversion columns contain `tv`.
* For modern and medieval diploid genotypes, value and expected give observed and expected conflicts. For direct historical genotypes, value gives the standardized agreement score and expected gives the summed expected agreement before standardization. Medieval rows also include the directly observed checks. The [registration](DESIGN.md) gives the formulas and selection thresholds. Genotypes with insufficient information remain missing. The allele checks cannot identify phase, the assignment of alleles to the two physical chromosome copies.
* [Masks](outputs/masks.tsv) use hexadecimal bytes with the first person in the least significant bit of the first byte. Original excludes starting members. Eligible also excludes prior overlapping links. Possible records marker adequacy on both sets before membership exclusions. Discovery excludes members. Check contains the full check profile used for reassignment. Validated is the intersection of discovery and check in round one. [Dense masks](outputs/dense_masks.tsv) use only the last 328 people in the same order. Their simulated column records one imposed sharing draw per comparison. [Dense scores](outputs/dense_candidates.tsv) include all discovery passes.
* [Counts by starting group](outputs/summary.tsv), [counts by recipient group](outputs/subgroups.tsv) and [shuffle distributions](outputs/null_counts.tsv) retain the denominators. The archive column in [additions](outputs/additions.tsv) records a later inspection of selected studies. Pass, failed and listed preserve the older segment classifications. Carrier entries indicate a full or shorter window in the earlier carrier search on an overlapping starting interval. NA means no corresponding entry in the checked tables. [Direct comparisons](outputs/direct.tsv) follow the [separate follow-up design](DIRECT_CHECK.md). Dense overlap flags intervals shared with the denser historical screen.

## Scope of the literature search

The documentary comparison used the community names Chuetas, Majorca, Mallorca, Belmonte and Bragança in combination with crypto-Jews, Conversos, genome-wide, autosomal, mitochondrial DNA and genotypes. We traced citations from the [Mallorcan study](https://www.nature.com/articles/s41598-020-78487-9) and [Portuguese review](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2015.00012/full) to the [Bragança sequencing study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4402619/) and [earlier Belmonte data](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0002062). The [nine-locus study](https://pubmed.ncbi.nlm.nih.gov/11009060/) and [38-marker study](https://pubmed.ncbi.nlm.nih.gov/26610303/) lack the required density. This search records selected public evidence for three communities. It supplies no systematic estimate of all available datasets or of ancestry in Iberia.
