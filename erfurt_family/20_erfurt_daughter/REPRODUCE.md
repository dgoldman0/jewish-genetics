# Reproducing the daughter's paternal observations

## Audit with the compact records

Use Python 3.11 or later in this directory. `python3 -B verify.py` checks the four study specifications, the complete set of 23 tables and the figure. It recomputes the regional shifts and chromosome omissions, class totals, direct test outcomes, exchange frequencies and agreement between overlapping windows. `python3 -B verify.py --sources` also stages the public inputs under ignored `work/inputs/` from the frozen Git objects. It checks the preceding sister totals, the boy's original map, the first chromosome 5 checks and the chromosome 6 array counts. Both commands use the standard library. `python3 -B figure.py` rebuilds the map from the four-centimorgan rows of [blocks.tsv](outputs/blocks.tsv).

The [primary design](DESIGN.md) was registered at `fa452f8` before scoring. Three subsequent specifications address results already seen. The [withheld positions](DIAGNOSTICS.md) at `c9e8dc7` follow the chromosome 1 ranking. The [exact permutation audit](CONTROL.md) at `3a62555` follows inspection of tied maxima. The [three family members](FAMILY.md) at `4e725fb` follow the chromosome 4 direct checks. The original decisions and comparison windows stay fixed.

## Rebuild from the public data

The [68 input records](outputs/inputs.tsv) give source revisions, accessions, byte counts and SHA-256 checksums. The public Erfurt data come from the Allen Ancient DNA Resource v66.p1 and the archived imputation of PRJEB53475 and PRJEB106907. Study 15 supplies the previously inferred transmissions. The Study 17 chromosome 6 grid contains the public Bray participants from GSE23636. The [people table](outputs/people.tsv) records grave, age, date, assay, quality and damage fields. The analysis uses one record per person and checks the assay against the archive before comparing alleles. The 15 comparison people include nine in Erfurt-ME and six in the remaining Erfurt group. The two children and their mother supply the family observations. The girl has no diploid imputation in the archived panel.

Run `python3 -B stage.py` locally. Transfer the scripts, specifications, figure, compact tables and `work/inputs/` with relative paths to a fresh folder under `~/jewish-genetics/` on the workstation. [prepare.py](prepare.py) locates the shared public matrix and 22 imputation files by their manifest paths. It also resolves the public marker and annotation files, the reserved observations from Study 6, the Study 15 family files and the aligned array from Study 17. Reproductions using different cache locations can adjust these paths, retaining the checksums. The scripts read the archives in place.

The recorded run used Python 3.11.18, NumPy 2.4.6 and h5py 3.16.0. [run.sh](run.sh) sets low CPU and disk priority and one numerical thread. From the workstation study directory use fresh destinations for each command.

```bash
set -e
bash run.sh prepare.py prep
bash run.sh regions.py prep regions
bash run.sh contacts.py prep contacts
bash run.sh diagnostics.py prep contacts diagnostics
bash run.sh audit.py prep contacts exact
bash run.sh family.py prep contacts relatives
for dir in prep regions contacts diagnostics exact relatives
do
    for file in "work/$dir"/*.tsv
    do
        cmp "$file" "outputs/${file##*/}"
    done
done
bash run.sh verify.py
```

Two runs on GEEKOM produced identical chromosome files, prepared observations and result tables. One complete pass took about 19 seconds with the public inputs cached. Peak resident memory was about 1.7 GiB. The scripts write the marker products under `work/`. The [product ledger](outputs/products.tsv) identifies the 22 daughter files and two supporting arrays by checksum. Each chromosome file carries GRCh37 coordinates, genetic distances, reference and alternate bases, variant class, the daughter's inferred paternal allele (1 for alternate, 0 for reference), the evidence class and both imputed genotype probabilities. Each row records a transmission to one child. Adjacent rows can come from different paternal chromosome copies.

## Inheritance calculations

The Study 15 reader checks the map, alleles, marker partitions and packed single-allele calls. Each chromosome must reproduce every field of the earlier mother–son product and all archived sister counts. The [alignment](outputs/alignment.tsv) includes 66,831 daughter observations on the common usable grid before regional exclusions. The search excludes 25–35 megabases on chromosome 6 and 7–13 megabases on chromosome 8 inclusive. Among 44,301 remaining positions where the mother has a homozygous genotype with probability at least 0.99, the girl shows the other allele at 2,584. One coincides with incompatible mother–son genotypes and stays outside the search.

The main comparison retains the registered genotype filters. Of the 772 positions that suggest different paternal alleles, 485 have a direct maternal call, all in agreement. Of 495 with a direct call in the boy, one conflicts with his inferred genotype. A single observed allele agreeing with a homozygous genotype cannot establish that both copies carry it. The original reads also contributed to imputation. At the 0.999 floor, the newly covered category still requires that the boy fell below 0.99 originally. The stricter chromosome 1 diagnostic additionally removes conflicts with direct observations of family homozygotes.

[Regional tests](regions.py) start each 4 or 8 cM interval at 1 cM plus an integer multiple of its width, include the left endpoint and use the imputation map. The first bin can extend below zero. The plot clips the drawing at zero. One or more different paternal alleles at transitions mark a bin for checking. Transversions supply two disjoint denominators, the mother and boy homozygous for the same allele, and the mother homozygous with the boy heterozygous. The fractions measure how often the daughter shows the allele absent from her mother. The predicted differences have opposite signs. [rotations.py](rotations.py) uses the flagged rate minus the other rate for the first and reverses the subtraction for the second. Each random draw shifts whole flags within each chromosome, preserving the numbers of flagged bins and the spacing between them on the circle. The upper tail includes ties with a one-count correction. The four-centimorgan test at 0.99 is primary. The other widths, filters and [directly observed subset](outputs/observed_blocks.tsv) show sensitivity. Regional coverage and shared ancestry can affect these comparisons.

## Contacts and controls

The [earlier comparisons](outputs/prior.tsv) use inclusive physical bounds. The chromosome 6 interval runs from 16,369,767 to 21,971,326 on GRCh37. Its two halves meet at 37 cM. The four modern samples are B0014, B0019, B0210 and B0136. Their established grid has 224 jointly typed positions with paternal observations from the boy. The script checks 115 in the left half and 109 in the right, including 29 and eight distinguishing the parents. A single sampled allele that differs from the girl's paternal allele could come from the comparison person's other copy. Only an opposing homozygous genotype excludes both copies, conditional on accuracy.

[contacts.py](contacts.py) applies the Study 4 window indices to the original autosomal grid. One window on chromosome 15 has no markers in its first half and cannot qualify. Each person's score sums minus the natural log of the fraction of called targets permitting the allele. Positions require at least two called targets. A window requires a compatible transition in each half and zero conflicts among called transitions. All comparable transversions contribute to a separate compatibility check. The [rankings](outputs/ranked.tsv) and [199 exchanges per query](outputs/draws.tsv) include the repeat and additional sets separately. Ties count against the observed score. The control permutes whole right-hand person labels within the two groups and holds the permutation across all 813 windows. The [exact calculation](counting.py) counts the permutations in each group against the [largest scores for each pair of labels](outputs/pairings.tsv), then multiplies the two counts. The 9! × 6! assignments are equally weighted.

The [direct checks](outputs/window_checks.tsv) use each of the two older reserved marker partitions. They require 30 observations including six transversions inside, 300 including 60 transversions outside, and nonzero outside mismatch counts in both marker sets. The inside mismatch rate must fall below 90% of the outside rate overall and below the outside rate on transversions. The [family comparison](outputs/family.tsv) shows both inclusion and exclusion of assigned markers. The [additional diagnostic](outputs/withheld.tsv) instead excludes every site with a high-confidence maternal homozygote, independent of the daughter's observed allele. Its count of similarly low mismatch rates uses windows for the same person and query with at least as many observations. The overlapping windows, imputed genotypes and direct calls share information, so these comparisons describe consistency without estimating an independent probability of relatedness.
