# Reproducing the Dobrić follow-up

The [design](DESIGN.md) precedes the main tests. The [quarter checks](DIAGNOSTICS.md), [library checks](READS.md) and [fourth-person sensitivity](SELECTION.md) each specify what had already been observed. The [input register](outputs/inputs.tsv) records source revisions, accessions, file sizes and SHA-256 digests. The [decision table](outputs/decisions.tsv) keeps the original search separate from the shorter comparison.

## Data and measurement

The [historical records](outputs/people.tsv) give the chronological, assay and quality evidence for the first five burials. The [Dobrić study](../12_dobric_marmara/REPRODUCTION.md) verifies grave 8, the Marmara dates, chromosome counts and all three libraries. We kept its exact sites and reproduced the single-call, array and imputed results from the [network search](../11_marmara_network/REPRODUCTION.md) byte for byte before scoring. The new analysis also recovered the earlier 1,024 maxima per cohort and the earlier search results for the 23 eligible supplementary profiles. Coverage thresholds, old quality flags, dates under review, eight aliases and the duplicate Erfurt assay retain their earlier treatment. Each historical source appears once per measurement method. The 48 eligible imputed targets are included among the people with direct observations.

The [Tàrrega and Erfurt study](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) identifies the medieval family and its public sequencing data. Both of the Erfurt woman's assays come from the same person. We retained the archive's mitochondrial warning for the combined assay and the absence of an X contamination estimate in the Tàrrega register. The [Venosa table](outputs/context.tsv) records the published layer date, the conflicting archive assignment and the mitochondrial estimate. The [previous Venosa quality report](../../medieval_jewish_kinship/outputs/stage4b_imputation_qc.tsv) supplied the terminal damage measurements for the nuclear library. Contamination estimates from the mitochondria alone cannot settle nuclear contamination.

[Four public inputs](outputs/archive.tsv) supplied the chromosome 1 observations. We aligned the Tàrrega whole-genome and capture reads separately to hs37d5 with BWA MEM, preserving library identifiers, then merged and removed duplicates. The original Dobrić alignment uses GRCh37 coordinates. Both extraction passes returned identical counts for [Dobrić](outputs/I26709_counts.tsv) and [Tàrrega](outputs/ROQ7_counts.tsv). We also reacquired the [Venosa alignment and index](outputs/venosa_files.tsv), verified the chromosome names and lengths, and ran the same chromosome 18 counter as in the earlier studies. Two counts agreed across the chromosome. Independent Python recounts agreed in [three windows](outputs/venosa_windows.tsv).

Primary observations require mapping and base qualities of at least 30, omitting 255 and trimming five bases at both ends. Strict observations require 35, ten bases trimmed and gapless unclipped reads. Both exclude unmapped, secondary, supplementary, duplicate and failed reads. The additional between-marker comparison uses fragments missing every historical marker. The [alignment audit](outputs/orientation.tsv) aligns all 945 chromosome 1 grid sites by base and position. Where alleles could be checked, the primary observations agreed with all 503 Dobrić and 208 Tàrrega homozygotes. The original Venosa observations agreed with 197 of 197 high-confidence homozygotes with at least three unanimous reads on the earlier 755-site grid. These checks use the same libraries that contributed to imputation.

## What the scores measure

For a site with alternate allele frequency *p*, a person under the background model carries two alleles drawn independently at that frequency. In the proposed model one comes instead from the shared copy with alternate probability *q*. Given the dosage 0, 1 or 2, the probability of an alternate base in a read is 0.01, 0.50 or 0.99. Sum over possible allele pairs and take the natural logarithm of the likelihood ratio. A positive sum favors the proposed copy. Dependence across nearby sites prevents reading the sum as independent evidence or as calibrated odds.

On chromosome 1, the [phase assignments](outputs/phase.tsv) come from confident calls in both medieval relatives, including the flanking assignments described in the design. The two possible copies use *q* of 0.99 or 0.01 at assigned positions. Score Dobrić against each on common variants only. The [copy controls](outputs/copy_controls.tsv) compare to the larger of the two scores in each simulation. The [direct control](outputs/pair_control.tsv) instead calculates *q* from the Tàrrega reads alone, integrating over the other chromosome. It conditions on this locus and this Tàrrega library. The earlier pooled result and interval selection used overlapping evidence.

On chromosome 18 the sources supply *q* under a proposed shared allele. For each possible allele, multiply the population prior by the product of the source read likelihoods, allowing each source its own independently drawn second allele. Normalize across the two alleles. The [three-person models](sharing.py) also enumerate all possible assignments of independent binary alleles to the proposed chromosome copies and all 27 genotype triples. The letters Z, I and D denote Zeytinliada, İznik and Dobrić. A two-letter model allows only the named pair to share. In a model ending in `_two`, the named person shares a different copy with each of the other two. The triangle assigns one different shared copy to each pair. Site probabilities are exact under these assumptions. Simulated chromosomes preserve linkage across the full region. The observed difference between the common and Marmara-only models recovers the earlier direct score of +30.6990008.

For the search, historical single calls sample one allele at random. Diploid targets use unphased genotypes. Both allow 1% error per allele. Use the 334 sites covered in all three libraries from 52.75 to 54.25 cM. Each target needs 40 observations, at least ten on either side of 53.50 cM, and eight transversions. Apply the same requirements after stricter filtering of the source libraries. Global frequencies use 2,504 reference donors in place of 503 European donors. They leave the observation set unchanged. The [full register](outputs/outward.tsv) retains each target and measurement type, including insufficient coverage. AA and BB are the two anonymous Behar and Bray array panels, respectively. The network field indicates membership in the previous comparison list, including controls. It conveys no inference about personal identity or ancestry.

## Simulations and their limits

The [original replay](outputs/selection.tsv) searches real people with simulated source chromosomes. The [read selection checks](outputs/retest.tsv) instead hold the sources fixed and give each simulated candidate two linked European chromosomes on a real genotype coverage mask. Reading the selected person's same two chromosomes again at the focal library depths preserves the dependence between selection and follow-up. Masked donor genotypes approximate imputation. The read controls draw fresh errors at the specified depths. A different trial can reuse a donor. The smaller historical panels, modern arrays and the European donor panel differ in ancestry, ascertainment and coverage.

The [shorter search](outputs/quarters.tsv) includes the maximum across both quarters and the full selected 1.5 cM for each of 1,024 simulated sets of three sources. It uses the real target measurements. The [fourth-person sensitivity](outputs/fourth.tsv) holds those three source libraries fixed, simulates eligible imputed targets, and repeats the read comparison after choosing a person and quarter. The strategies labeled full choose a person first. Those labeled quarter optimize both choices together. The same simulated person receives identical reads if selected twice. Neither experiment reconstructs every prior decision. A zero exceedance count describes a finite model comparison.

The [Venosa comparisons between markers](outputs/venosa_pairs.tsv) use all available positions with at least two reads per person after removing the original marker and imputation grids. For each pair subtract the mean within-person mismatch from the between-person mismatch and compare with the same distribution of read depths and distances to excluded markers elsewhere on chromosome 18. The reference pool excludes 38.5–70 cM. Each nonoverlapping control window is excluded from its own pool. At least 1,000 matched positions are required per control. Smaller values of the adjusted difference indicate closer agreement. This analysis includes invariant bases and therefore asks a different question from the common-variant score.

## Commands and resources

From this directory in a clean checkout with Python 3.11 or later, the compact audit needs only the standard library.

```sh
python3 -B verify.py
sha256sum --quiet -c CHECKSUMS.sha256
```

For the full source audit, place the two open-access supplements from [PMC8462907.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8462907/) in the ignored work directory. The source register checks their published file identities against the recorded digests. The commands require Git history. The numerical tests also require NumPy.

```sh
mkdir -p work
base=https://pmc-oa-opendata.s3.amazonaws.com/PMC8462907.1
curl --fail --location "$base/sciadv.abi7673_tables_s1_to_s4.zip" --output work/venosa.zip
curl --fail --location "$base/sciadv.abi7673_sm.pdf" --output work/venosa.pdf
python3 -B verify.py --sources
python3 -B register.py
python3 -B -m unittest test_models
```

Transfer the Python files, top-level TSV files, staged `work/source/`, `outputs/inputs.tsv`, `outputs/archive.tsv` and `outputs/context.tsv` into a fresh study directory on the compute host. The six public input directories of the earlier [network study](../11_marmara_network/REPRODUCTION.md) retain their order and relative paths. Append the directory containing the Dobrić chromosome 18 counts. The public cache must also contain the files recorded in [reference.tsv](reference.tsv). Set these paths as shown and put aria2c, BWA, samtools and the Python environment on the executable path.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
set -- "$cache" "$woman" "$infant" "$counts" "$prepared" "$imputed" "$dobric"
nice -n 15 python -B -m unittest test_models
nice -n 15 python -B recount.py "$cache" --release
nice -n 15 python -B acquire_venosa.py
nice -n 15 python -B count_venosa.py "$cache"
nice -n 15 python -B count_venosa.py "$cache"
for folder in outputs work/repeat
do
  for program in medieval marmara venosa
  do
    nice -n 15 python -B "$program.py" "$@" --out "$folder"
  done
done
```

The downloader keeps aria2 control files with partial downloads, caps connections at four and verifies size, archive MD5 and SHA-256. For the Venosa restart it reduces the minimum split from 10 MiB to 1 MiB to distribute the last ranges. The original run prefetched the two Dobrić files with the previous study’s downloader, using the same routine as the recount. The recount also records the verified file identities when starting without a prefetch. Each new library occupies its own stage. The chromosome 1 command releases completed raw files after duplicate counts agree. Repeating the same command preserves completed counts. The worker used Python 3.11.18, NumPy 2.4.6, pysam 0.24.1, cyvcf2 0.35.1, h5py 3.16.0, a C++17 compiler, BWA 0.7.19 and samtools 1.25.

Return the compact TSV tables in both result directories. The local register includes the new count digests once the counts are recorded. Run the following locally.

```sh
python3 -B register.py
python3 -B conclusions.py
python3 -B verify.py --sources --compare work/repeat
```

After successful verification, run `nice -n 15 python -B count_venosa.py "$cache" --release` in the worker directory. It checks the completed alignment, index and saved count identities before releasing the two archive files.

The archive downloads for three people totaled 1,567,212,453 bytes including indices. Dobrić took 275 seconds. The chromosome 1 recount including the Tàrrega downloads, alignment and duplicate counts took 267 seconds with peak resident memory of 5.71 GiB. Venosa took about 6.5 minutes including a restart. Its chromosome count took 3 seconds and 1.99 GiB. Each complete scoring pass took about 41 seconds on one low-priority worker. The [repeat register](outputs/repeat.tsv) records 38 identical output tables.
