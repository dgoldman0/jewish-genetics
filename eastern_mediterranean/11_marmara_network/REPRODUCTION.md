# Reproducing the chromosome 18 network search

The [original plan](DESIGN.md) fixes the region, eligible observations, comparisons and interpretation. The [additional panel check](SUPPLEMENT.md) and [family comparison](FAMILIES.md) record what was known before each extension. The primary rankings and threshold use only the original four groups. No new sequence files were downloaded.

## Sources and coordinates

The [input register](outputs/inputs.tsv) pins the code, comparison tables and public caches by size and SHA-256. The two libraries from the Southern Arc project (PRJEB54831) are the same partially treated double-stranded nuclear captures used in the [previous read analysis](../10_marmara_reads/REPRODUCTION.md). That study documents the dates, contamination and damage review, sample identity and genome build. We used its primary counts with base and mapping qualities of at least 30 and five bases removed from each end. The strict counts require 35, ten bases removed per end and no gapped or clipped alignments. [Source checks](outputs/source_check.tsv) reproduce all original counts at the 1,454 historical markers and compare single-allele observations with unanimous reads.

The earlier genetic map places the half-open 51.25–54.25 cM interval at bases 29,547,705 through 33,792,521 on chromosome 18 of GRCh37. We interpolated genetic distance between consecutive map markers. The [coordinate check](outputs/coordinates.tsv) gives the same sites for each earlier entry by both genetic distance and physical position. The [historical comparison](outputs/layers.tsv) also checks both coordinate systems. The column for prior chromosome 18 tracts in the coordinate check covers the expansion studies alone.

The public historical matrix includes the Allen Ancient DNA Resource v66.p1 and the Tàrrega calls from PRJEB107193. We verified the archive records against the [prior quality register](../../modern_placement/04_backward/outputs/quality.tsv), preserving assay differences, single-allele calls, damage and contamination flags. The [identity review](../../diaspora_survey/outputs/raw_identity.tsv) identifies eight repeated burials. The [date review](../../diaspora_survey/outputs/dates.tsv) identifies unresolved chronology. We removed the two source people, retained one representative per repeat and withheld positive recommendations for unresolved records.

The public Behar and Bray arrays retain the [single-person study's](../../modern_placement/08_single_seed/README.md) order and anonymous codes. We required a unique reference position, a unique modern record, compatible bases and a strand assignment free of ambiguity. For Bray we matched marker identifiers. [All 260,493 previously aligned calls](outputs/arrays.tsv) agreed. The original prediction sets used only 40 or 43 alleles. The [reconstruction](outputs/recovery.tsv) recovers the original 39 comparisons under each reference choice. Historical scores for people included in a frequency reference are descriptive.

## Scoring and validation

At each site the probability of the proposed shared allele starts at its frequency among 503 European reference donors from 1000 Genomes phase 3. Each source also has a second independently sampled allele. For the two possible shared alleles we sum over that second allele in each source and multiply their read likelihoods. Reads from a heterozygote have probability 0.5 of either base. A homozygote has 1% probability of error per read. We normalize the two weighted likelihoods to obtain the posterior for the proposed allele.

For each third person we compare the probability of the observed genotype under the proposed copy plus one background copy with its probability under two background copies. We allow 1% symmetric error per allele. For single calls we average over the chromosome sampled. For unphased diploid genotypes we sum over allele order. A missing call contributes zero. The sum of natural log ratios ranks candidates. Linked markers prevent its interpretation as a calibrated odds ratio. The second frequency analysis uses all 2,504 reference donors at the same sites. The strict analysis changes the read filter only.

A separate comparison requires at least six reads per source, likelihood at least 20 times the next genotype, no third base, compatible calls and at least one homozygote. Only these predictions can produce the incompatibility counts. A single observed allele can come from the other chromosome. An opposite homozygote excludes the predicted allele at that site if both calls are correct. The same logic identifies transmitted alleles in the two parent–child pairs. We leave two heterozygotes unresolved.

The [medieval imputation](outputs/imputation.tsv) uses the existing phased chromosome 18 reconstruction for Tàrrega and Erfurt. The [additional imputation](outputs/extra_qc.tsv) uses the saved grid of 1,101,011 positions from the historical surveys, including sites outside the original Marmara marker set. We verified chromosome order, positions and alleles, and recovered all 24 genome-wide quality fractions to rounding. The two grids have different coverage. Both require genotype probability at least 0.99 for the actual genotype and at least 65% of genome-wide calls at that confidence per eligible person. Among confident homozygotes also observed directly there were 14 differences in 18,556 medieval comparisons and 14 in 11,936 additional comparisons. All 5,684 transversion comparisons agreed. This verifies alignment using related inputs. Correlated errors can remain.

The [controls](outputs/maxima.tsv) use 1,024 sets of four distinct European donors with NumPy seed 1805125. Draw a random phased copy from each donor. The first supplies the simulated shared chromosome, the next two supply the remaining source chromosomes and the fourth supplies the other chromosome for the insertion test. Hold source depths, target masks and marker positions fixed. Simulate read counts and apply the same primary model. For chance agreement, search the real targets and record the maximum score across all eligible, sufficiently covered records, including those carrying warnings. The higher 95th percentile is the 973rd sorted maximum. For the [additional grid](outputs/extra_maxima.tsv) replay the same draws and calculate a separate maximum.

The [insertion experiment](outputs/power.tsv) places the shared copy in a simulated third person. Recovery requires a score above the search threshold, sufficient coverage and positive scores in both halves and on transversions. It measures the primary screen before additional sensitivities or metadata review. It assumes accurate genotypes apart from independent allele errors and does not rerun imputation. Simulations share reference donors across trials. The scores condition on the selected region and are sensitive to ancestry, linkage and reference choice.

## Commands

In this directory a clean checkout with Python 3.11 can verify the compact results without access to the caches. The source reconstruction also needs Git history. The model tests require NumPy.

```sh
python3 -B verify.py
sha256sum --quiet -c CHECKSUMS.sha256
python3 -B verify.py --sources
python3 -B -m unittest test_model
```

For a complete replay, prepare the public data identified in the register. The cache root contains the listed relative paths. The next two directories contain the original panel counts and the infant directory also contains the map. The remaining directories contain the chromosome-wide counts, the prepared modern arrays and the indexed medieval chromosome file. Generate the frozen tables in the repository with `python3 -B materials.py`. Transfer the study scripts, `extra_pins.tsv`, `work/source/`, `outputs/entries.tsv` and `outputs/inputs.tsv` to an isolated directory on the compute host. In that directory run the following with the six paths set.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
for folder in outputs work/repeat
do
  nice -n 15 python3 -B run.py "$cache" "$woman" "$infant" "$counts" "$prepared" "$imputed" --out "$folder"
done
```

Bring the two sets of compact tables back to the same relative directories. Run `python3 -B verify.py --sources --compare work/repeat` to compare the tables and regenerate the [repeat record](outputs/replay.tsv). The production environment used Python 3.11.18, NumPy 2.4.6, cyvcf2 0.35.1 and h5py 3.16.0. The checksums describe this environment. Other numerical libraries or random number implementations may differ.
