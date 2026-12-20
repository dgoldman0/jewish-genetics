# Reproducing the Erfurt phase study

## Compact checks

Run the following commands in this directory with Python 3.11 or later. The first checks the 18 compact tables without loading any genomes. It checks hashes, comparison groups, fixed phase choices, allele counts and the reported outcomes. The second rebuilds the source register from Git, requiring Jewish genetics revision `106b6f0` and the sibling public `adna-cross-site-kinship` repository with revision `55a7070` in its history.

```sh
python3 -B verify.py
python3 -B verify.py --sources
```

The [design](DESIGN.md) was committed at `7d4e7f3` before scoring. The [reference comparison](PLAN.md) followed inspection of those scores. The code checks both design digests. The [manifest](outputs/inputs.tsv) pins the repository records, original genotypes, discovery register, array exclusions, allele maps, imputation, 1000 Genomes panels and Beagle executable. Its two Study 8 files use the SHA-256 digests carried by the archived modern lock.

## Compute replay

In a fresh compute staging copy, create `work/refs` using `python3 -B stage.py` at the repository checkout. The study ships with its manifest. The staging command checks an existing copy for equality. Copy the scripts, both plans, `outputs/inputs.tsv` and `work/refs` into a fresh study directory under `~/jewish-genetics/` on GEEKOM. All genotype inputs stay in the public compute cache. The paths in `prepare.py` point to that archive. On another installation, map those cache directories to the same public files and preserve the digest checks.

The study used OpenJDK 25.0.5.1, Beagle 5.5 (27Feb25.75f), Python 3.11.18, NumPy 2.4.6, h5py 3.16.0 and pysam 0.24.1. All stages run at low priority. Up to four one-thread Java jobs run simultaneously, each with a 1,536 MiB heap limit. Intermediates stay in ignored subdirectories. The following names refer to fresh runs.

```sh
bash run.sh prepare.py first
bash run.sh phase.py first pilot pilot
bash run.sh phase.py first phases full
bash run.sh score.py first phases pilot results
bash run.sh reference.py first reference
bash run.sh prepare.py second
bash run.sh score.py second phases pilot repeat
bash run.sh reference.py second reference_repeat
diff -qr work/results work/repeat
diff -qr work/reference work/reference_repeat
```

Each alignment took about 10 seconds with 1.7 GiB peak memory. The pilot took 31 seconds and the 18 phase jobs together took 164 seconds. Each scoring pass took under a second, and each reference pass took about 9 seconds. The chromosome 6 pilot and first full-panel job used the same seed and reproduced the same calls. The second alignment reproduced both input arrays byte for byte. Both scoring passes used the saved phase calls. All resulting tables agreed byte for byte, including the separately repeated reference comparison. Compare the TSV files in the two result directories (`results` and `reference`) with the tracked outputs. Store only the compact tables in Git.

## Marker accounting

* The [array alignment](outputs/alignment.tsv) starts from the 467 unrelated inlier participants from Bray et al., GEO GSE23636. It checks sample order and all previously aligned genotypes across both intervals and their flanks. Ambiguous strands, duplicate mappings and discordant variant identifiers are omitted. The map and intervals use GRCh37. One allele mismatch at chromosome 6 position 23,491,144 in the Hungarian flank excluded that record from comparisons across platforms. All original Study 15 markers aligned. The two [replication](outputs/replication6.tsv) [tables](outputs/replication3.tsv) record checks of the original counts.
* The [identity table](outputs/identity.tsv) links public dates, capture type, release, damage and contamination records to each comparison. I14741 combines 1240k and Twist capture. The boy, mother and I14851 have 1240k data and damage warnings. The Hungarian target also has 1240k data and lacks a mitochondrial contamination estimate. Its reported X and haplotype contamination intervals have upper bounds of 0.006 and 0.003. All 51 records passed the prior release filters. Every main comparison retains a transversion count.
* Use original GRCh37 marker bounds for the extra observations. Genetic distance for additional positions comes from linear interpolation on the historical map. Genotypes use dosages of the aligned first allele. At an imputed site this is the alternate allele. Both boy and mother require genotype probability ≥0.99. A homozygous child fixes both transmissions when compatible with his mother. A heterozygous child with a homozygous mother fixes one transmission from each parent. The same rule applies to the previously unused imputation positions.
* Beagle receives the observed modern genotypes and marker map only. Full-region phase estimation includes extra markers and the flanks. [Phase logs](outputs/phasing.tsv) record input digests and output call digests for each panel and seed. All 20,992,461 nonmissing genotype checks across jobs retained their dosage. Filled missing calls are discarded. Modern copy selection uses only the initial comparisons. Statistical phase therefore benefits from linked information outside the selection grid. The extra genotypes supply a separate sitewise check, and the seed runs measure sensitivity.
* In the phase tables, `original` means the initial array or historical comparison, `additional` means all newly comparable sites and `combined` means their union. The modern `fresh` subset excludes every marker in the original two aligned arrays. In the group and quartet tables, `extra` uses the same exclusion and also includes positions without a resolved paternal allele. `both_f` counts disagreements on both copies with the paternal allele, `chosen_f` counts differences on the single chosen copy and `other_f` counts differences on the other. The suffix `m` refers to the maternal template. Switching counts ignore homozygotes and count changes in the matching chromosome label at successive heterozygotes. They are a lower bound on phasing changes needed for sitewise agreement. Chromosome labels are arbitrary across runs. The quartet columns ending in `_vs_first` compare each chosen sequence to B0014 in the first full-panel run, always restricting to joint calls.
* The [Hungarian test](hungary.py) uses one directly observed allele at each called marker. It requires at least ten other eligible Hungarian observations per position and excludes records from the same locality. The 5,000 draws sample a peer with replacement. Missing sites take a random allele from that position's observed peer distribution. Paired alternatives replace half the observations in expectation with paternal or maternal alleles. The stricter decision requires lower paternal than maternal mismatch counts in each half in addition to the pooled conditions. Simulation rates are conditional on this model and the observed mask.
