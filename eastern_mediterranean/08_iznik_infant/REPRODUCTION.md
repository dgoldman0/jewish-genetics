# Reproducing the four İznik comparisons

The [original design](DESIGN.md) specifies the infant's four comparisons, the tests against the Erfurt alleles and the pedigree calibration. The [chromosome 18 investigation](FOLLOWUP.md) followed the discovery of an unexpected read match with ten incompatible genotypes. The [second marker selection](MARKERS.md) followed the first comparison of used and unused positions on chromosome 18. Both later checks are exploratory. The three plans and the earlier analyses have separate Git revisions in the [input register](outputs/inputs.tsv).

## Check the deposited results

Run these commands in this directory in a checkout of the research repository with Python 3.11 or newer. The compact checks use the standard library and earlier public tables in this repository.

```sh
python3 -B verify.py
sha256sum --quiet -c CHECKSUMS.sha256
```

The verifier checks the four comparisons, historical records, archive identities, earlier calls, allele rankings, markers, reference families, pedigree models, controls, calibration counts, repeat digests and table hashes. It also rebuilds the [comparison summary](outputs/comparisons.tsv). The [repeat](outputs/replay.tsv) matched all 71 numerical tables byte for byte. Both runs started from the same count arrays, previous imputation and archive panels and used the same seeds. This tests reproducibility of the calculations. The two passes share their biological observations.

For the full checks, set `KINSHIP_REPO` to a checkout containing the [pinned kinship software](https://github.com/dgoldman0/adna-cross-site-kinship/tree/a17edcfdd4a64b33bf849d6ce3001c61ebfd8793/03_adaptive_kinship). Set `WALDMAN` and `LAZARIDIS` to the two public study workbooks and `AADR` to the v66.p1 public annotation file identified by digest in the register. Staging uses both Git histories. The publication check reads the original sheets and reconciles the records with the regional surveys.

```sh
python3 -B verify.py --method "$KINSHIP_REPO"
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B verify.py --metadata "$WALDMAN" "$LAZARIDIS" "$AADR"
python3 -B -c 'from prepare import setup; setup(); import test_transfer, unittest; unittest.main(module=test_transfer)'
```

## Rebuild from the public sources

Preserve a copy of the deposited results and checksums for comparison. Begin in a clean working copy. The following commands retrieve the European Nucleotide Archive file lists, stage the frozen sources and record the [burial and assay metadata](outputs/people.tsv).

```sh
set -e
python3 -B prepare.py --metadata
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B sources.py "$WALDMAN" "$LAZARIDIS" "$AADR"
```

Use a fresh compute directory containing the study's Python files, `work/stage` and the four tables `archive.tsv`, `inputs.tsv`, `libraries.tsv` and `people.tsv` in `outputs`. These paths supply the previous public data.

| Variable | Input |
|---|---|
| `HISTORICAL` | [Historical search](../02_historical_search/README.md) directory with `work/wide` and `work/late` panels and `work/pilot.snp` |
| `PREVIOUS` | [Erfurt and Zeytinliada study](../07_erfurt_zeytinliada/REPRODUCTION.md) directory with genome and chromosome 19 counts in `work` for I13870, I14741 and I14820 |
| `FULL_SNP` | Full v66.p1 2M marker file identified in the register |
| `ERFURT_H5` | Chromosome 19 HDF5 file from the [32-person imputation](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) |

The compute environment used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1, pysam 0.24.1 with HTSlib headers and G++ 15.2.0. The imputation reader used Python 3.11.18, NumPy 2.4.6 and h5py 3.16. Set `H5_PYTHON` to that interpreter. The metadata use curl. The alignments use aria2 1.37.0, with `ARIA2C` pointing to the executable if needed.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/work"
nice -n 15 python3 -B extract.py map "$HISTORICAL" --full-snp "$FULL_SNP"
for person in I14844 I13868
do
    nice -n 15 python3 -B prepare.py --download "$person"
    nice -n 15 python3 -B extract.py "$person" "$HISTORICAL"
done
```

The [two alignments and indexes](outputs/archive.tsv) total 1,172,002,384 bytes. Each file uses one HTTP job with up to four connections and five-second checkpoints. After an interruption keep the `.part` and `.part.aria2` files together and repeat the loop. Completion requires a successful exit, cleared control file, expected size and matching archive MD5. The downloader also calculates SHA-256. Four offline tests cover interruption, an outstanding control file, a failed process and a bad digest. The grave 7 alignment also matches the earlier Erfurt study's digest.

The two new public alignments each contain 12 read groups in one half-treated 1240k library. Extraction checks sample and library identities, GRCh37 coordinates and sort order. The [infant](outputs/I14844_checks.tsv) and [grave 7](outputs/I13868_checks.tsv) recounts cover eight and six windows respectively. Reads must pass mapping and base quality 30, excluding the missing value 255. The counters omit five bases at each end and remove unmapped, duplicate, secondary, supplementary and failed records. We checked full base counts on chromosomes 15 and 19 in the infant and chromosome 15 in the Erfurt man against the panel and independent 250,000-base recounts. The previous study supplies the other three people's verified counts, including the young woman's combined 1240k and Twist data.

Unanimous calls at depth three or higher differed from the archived allele at [496 of 358,839 positions](outputs/I14844_agreement.tsv) in the infant and [66 of 84,850](outputs/I13868_agreement.tsv) in the man. The design required at least 1,000 positions with less than 2.5% disagreement. The archive damage estimates are 0.101 and 0.035 respectively. The reported mitochondrial consensus and male X estimates in the sample table provide separate contamination checks. Residual error in the autosomes remains possible. Extraction reads back the arrays before releasing the temporary alignments and indexes. On restart it verifies the source records and all count digests before reusing an extraction.

## Calculate the results twice

Use the same shell and working directory. The two executions each rebuild the Erfurt alleles and run the comparisons separately with four low-priority workers.

```sh
for trial in outputs work/repeat
do
    mkdir -p "$trial"
    PYTHONPATH="$PWD" nice -n 15 "$H5_PYTHON" -B work/stage/template.py "$ERFURT_H5" --out "$trial"
    nice -n 15 python3 -B query.py "$HISTORICAL" "$PREVIOUS" --out "$trial"
    for pair in zeytinliada grave5 erfurt_young grave7
    do
        nice -n 15 python3 -B pair.py "$pair" "$HISTORICAL" "$PREVIOUS" "$FULL_SNP" --workers 4 --out "$trial"
    done
    nice -n 15 python3 -B incidental.py "$HISTORICAL" "$PREVIOUS" --out "$trial"
    nice -n 15 python3 -B recheck.py "$HISTORICAL" "$PREVIOUS" --out "$trial"
    nice -n 15 python3 -B summary.py --out "$trial"
done
python3 -B verify.py --compare work/repeat
```

Return the compact output tables to the working copy. Regenerate the input register so it includes the four file digests calculated during retrieval. Check the results against the original deposited checksums.

```sh
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B verify.py --method "$KINSHIP_REPO" --metadata "$WALDMAN" "$LAZARIDIS" "$AADR"
sha256sum --quiet -c CHECKSUMS.sha256
```

Transfers took about 5 minutes 36 seconds altogether. Extraction took 8.8 seconds for the infant and 4.5 seconds for the man. The four pair analyses took roughly 2 minutes 20 seconds per pass on the shared workstation, including pedigree simulations and matched controls. The largest measured process used about 2.3 GiB. The retained working files occupied 2.1 GiB. The analyses reused the existing Erfurt imputation.

## How to read the measurements

The [preceding study](../07_erfurt_zeytinliada/REPRODUCTION.md) gives the allele likelihoods, genotype filter, scan costs and pedigree definitions. We regenerated the same [1,050 proposed alleles](outputs/template.tsv) and reproduced all 300 earlier score records before adding six infant read scores. The [regional rankings](outputs/ranks.tsv) require at least 200 sites, 40 transversions and 20 sites per genetic quarter. The subset requiring direct support from both Erfurt people covered 158 positions in the infant and failed this requirement. The [same-position check](outputs/same_positions.tsv) uses only the intersection of the infant's published calls and read counts. The archive and reads may come from the same molecules.

For each pair the primary scan excludes both families from its mixed frequency panel. Additional scans use the Anatolian reference and the mixed panel excluding all four families under comparison on that chromosome. Read profiles cover a grid of 1,145,078 markers plus 98,453 additional sites for checks. The primary scan uses a minimum distance of 0.02 cM between markers, 1% read error, an entry cost of 10 and a minimum length of 8 cM. Each pair's `scans.tsv` gives the exact target scores and the 55–77 cM grid scores used for chromosome 19 recovery. Chromosome 15 uses 40–58 cM throughout. Marker and off-panel comparisons use the grid boundaries, excluding a flank of one target length on each side from the exterior. For the fixed targets, recovery simulations keep observed flanks and depths. They compare 2,048 profiles per state, marker class and reference. These conditional simulations omit linkage between neighboring alleles and the initial selection of the pairs.

The [second spaced selection](outputs/reserved.tsv) removes every position used by the primary comparison and repeats the spacing procedure. The additional sums over all unused positions contain many correlated observations. Neither selection supplies a second biological sample. For the [unexpected chromosome 18 interval](outputs/additional.tsv), the genome-wide marker counts cover 527 joint genotype calls on the original grid. The [conflict experiment](outputs/zeytinliada_18_49.0_59.5/simulation.tsv) uses 276 positions with adequate reference information and at least six reads per person. The caller assigned both genotypes at 265 of those positions, including all ten conflicts. The simulation draws allele frequencies from reference counts with one half added to each allele, generates genotypes with zero or one shared copy, draws reads at measured depths and reapplies the same caller. Its 2% error sensitivity changes the generated reads and keeps the caller fixed.

The four comparisons each use 31 models and 8,192 histories per model, for 1,015,808 histories across pairs. Each set of histories supplies seven observation conditions, yielding 868 fits. The same random seeds recur across comparisons. The empirical background paths come from 462 western–Anatolian comparisons for grave 5, 441 each for the young woman and grave 7, and 210 distinct Anatolian pairs for the woman from Zeytinliada. People recur across these paths. Five documented families supply coverage-matched checks. A sixth comparison between Tàrrega and Erfurt supplies a detection control.

The four pedigree measurements are total length at or above 8 cM, total length at or above 12 cM, number at or above 12 cM and longest length. For each model the first 4,096 examples define the distance to the 64th nearest neighbor in the transformed measurements. The compatibility score is the fraction of the remaining 4,096 examples at least that distant, adding one to numerator and denominator. Scores of at least 0.05 pass the descriptive threshold. The many tied zero measurements limit resolution. The chromosome 18 fit retains the original 10.5 cM call so that the reader can assess its effect alongside the subsequent marker checks.
