# Reproducing the chromosome 10 search

## Compact audit

From the repository root, run the following command with Python 3.11 or newer and NumPy.

```sh
python3 -B chr10_carriers/verify.py
```

The audit checks the 15 result files against [saved hashes](CHECKSUMS.sha256) and the repository inputs against the [source manifest](outputs/inputs.tsv). It reviews the earlier counts, marker partitions, coverage, three training sets and ranks. It rebuilds the matched control lists for the main search, checks their family and assay exclusions, recalculates decisions from the stored scores and checks the summaries. The large source files are required to recompute the genotypes, scores and simulations.

## Public inputs for a full run

Use the repository tables at revision `59214df6135943536d7a298e448c9312850ebd44`. The original protocol is in [DESIGN.md](DESIGN.md). The secondary tests and the subsequent coverage diagnostic are in [FOLLOWUP.md](FOLLOWUP.md). Supply the following public inputs with the recorded sizes and SHA-256 digests.

* Set `PANEL` to the packed survey file `all.npz` rebuilt by the [survey assembly](../diaspora_survey/REPRODUCE.md). The roster order must match [people.tsv](../diaspora_survey/outputs/people.tsv). Set `SNP` to the Allen Ancient DNA Resource version 66.p1 compatibility marker file `v66.p1_2M_compatibility.aadr.patch.PUB.snp`. Keep the corresponding `.ind` file alongside it.
* Set `DIPLOID` to the 32-sample `ch10.h5` and `LIGATED` to `te32.chr10.bcf` with its `.csi` index from the [Tàrrega and Erfurt imputation](../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/). The [underlying public read manifest](../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/inputs.tsv) identifies the Tàrrega and Erfurt projects PRJEB107193 and PRJEB53475. The original [read damage](../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/bam_qc_damage.tsv) and [genotype confidence](../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/imputation_qc.tsv) checks apply.
* Set `REFERENCE` to the `all1240` directory of the 1000 Genomes hapROH reference, containing `chr10.hdf5` and `meta_df_all.csv`. Place the [Polish study](https://doi.org/10.1186/s13059-023-03013-9) spreadsheet `13059_2023_3013_MOESM2_ESM.xlsx` in `diaspora_survey/work/poland.xlsx` as in the survey. Rows 190 and 280 in its first sheet supply the archaeological dates for PCA0193 and PCA0334.
* Retain the survey's build, release, damage, identity, warning and dating review. Check [context.tsv](outputs/context.tsv) for each follow-up's archive limits. The original survey compared discrepant dates with source tables. Other dates here are the recorded archive ranges unless an explicit source check is given. Unknown damage or contamination estimates remain unknown. The additional assay search uses the exact master identifier before the first period. Other identifiers for a burial require a separate reconciliation.

The full replay used Python 3.13, NumPy 2.4.6, h5py 3.16.0 and cyvcf2 0.35.1. Use one numerical thread. From the repository root, run the following on a compute host with the public files.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -Bu chr10_carriers/run.py "$PANEL" "$SNP" "$DIPLOID" . \
    --bcf "$LIGATED" --ref "$REFERENCE"
python3 -B chr10_carriers/verify.py chr10_carriers/work/replay
```

For a separate initial check, omit both optional input paths and specify `--stage validation --output chr10_carriers/work/validation`. The full command runs those checks again. The complete replay on GEEKOM took 40.12 seconds and peaked at 809,640 KiB resident memory. A comparison to the saved 15 tables found no byte differences. The earlier variant calling, imputation and survey model fitting are excluded from this timing.

## Reading the tables

* [Templates](outputs/templates.tsv) record counts and hashes of the ordered fixed positions and their alleles, coded zero for reference and one for alternate. The [grid](outputs/grid.tsv) and [diploid audit](outputs/diploid.tsv) document alignment. For every one of the 32 comparisons, observed alleles agreed at over 99.7% of confidently homozygous sites. The repeat assays represent 31 people.
* [Withheld queries](outputs/withheld.tsv) and the [full screen](outputs/screen.tsv) use `n` for typed sites, `ll` for the natural log likelihood ratio in favor of one copy and `s` for the normalized score. Zero and one are model expectations for background and one copy. Individual scores can fall outside that range. `ts` denotes transitions and `tv` transversions. `left` and `right` split at 110.23 centimorgans. The four quarters have equal genetic length. `strong` restricts the full template to sites with two or three agreeing homozygotes and rematches controls. Ranks include the query and all eligible comparisons outside the trio. No trainer counts as a new observation.
* The [review](outputs/review.tsv) shows each selected person's full result or the corresponding half, including the [additional markers](outputs/extra.tsv). Results marked `near` have positive transition or overall support without passing the registered discovery or half tests. The secondary templates use the imputation reference frequency field `RAF`. The probabilities for all 5,987 original sites matched across the two files. The full template fixed 297 of the 387 extra positions, including 66 transversions.
* [Insertions](outputs/insertions.tsv) include all additional representatives, with ineligible trials assigned zero recoveries. [Thinning](outputs/thinning.tsv) uses real observations. [Reference comparisons](outputs/reference.tsv) use 400 distinct public donors in groups of four. All draws use NumPy's default random generator with the registered seeds.
