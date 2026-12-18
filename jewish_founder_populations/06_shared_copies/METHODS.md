# Reproducing the chromosome copy comparison

The [design](DESIGN.md) fixes the two intervals, the alternative sharing arrangements and the recovery criteria. The analysis uses GRCh37 coordinates. Chromosome 5 covers 147,188,475–150,955,813 base pairs. Chromosome 15 covers 79,349,337–87,453,736 base pairs. The [source manifest](outputs/inputs.tsv) gives SHA-256 digests for the arrays, genotype calls, maps, software and input records. The [public marker sets](../02_medieval_networks/README.md) define the interval endpoints. The 1000 Genomes maps give lengths of 6.617 and 8.349 centimorgans within those limits.

## Staged inputs and programs

Use Python 3 with NumPy, pysam and Matplotlib, plus Java for [Beagle 5.5, 27Feb25.75f](https://faculty.washington.edu/browning/beagle/beagle.html). Place the [program archive](https://faculty.washington.edu/browning/beagle/beagle.27Feb25.75f.jar) and the [1000 Genomes population labels](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel) under `work/`. The remaining large inputs come from the [public diploid reconstructions](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) and the [public array alignment](../../medieval_jewish_diaspora/04_sepharad_segments/README.md). Reuse the matching versions of those files from the manifest.

Run the following commands in this study directory. The first four require the staged source arrays. The final two can run from the compact results.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 prepare.py
python3 phase.py
python3 score.py
python3 conditional.py
python3 analyze.py
python3 verify.py
```

The preparation checks each public sample identifier against its recorded row and compares allele dosages at aligned positions with both earlier grids. The [coverage audit](outputs/coverage.tsv) counts earlier markers absent from the biallelic simulation reference. The [Erfurt records](outputs/burials.tsv) retain release dates, assay, damage and contamination fields. The two 1240k capture samples each have a release assessment of Pass. I13865 carries a damage warning. A transversion check limits susceptibility to these changes.

## Which copies match?

For each partner three separate [Beagle phasing runs](https://doi.org/10.1016/j.ajhg.2021.08.005) use 1,773 array participants including that person and excluding the other partner. The runs also include 150 simulated individuals, one member of each calibration pair. Shared background samples can induce correlated errors. The phased Erfurt genotypes and their posterior probabilities come from the earlier GLIMPSE2 reconstruction. The genotype probability measures confidence in the allele count. It cannot certify that adjacent alleles were assigned to the same chromosome copy.

Each digit of a three-digit assignment selects copy 0 or 1 in the order Italian, Ashkenazi, Erfurt. The digits are arbitrary within a run and carry no parental labels. The discovery markers determine one assignment. At every additional marker, agreement requires all three chosen alleles to be identical. Gains are differences in the number of agreements after changing just one person's copy. The quarter comparison repeats the choice using discovery markers within each quarter and evaluates it on the corresponding additional sites. It allows a change of copies at each quarter boundary.

The separate observed-allele comparison uses a site only if the modern genotypes force an allele under the shared-copy assumption. A single observed ancient allele can come from either chromosome. We therefore average the two proposed ancient allele probabilities, then allow symmetric errors. Background frequency is the alternate allele count plus one half divided by the number of called chromosomes plus one in the other 323 array participants. A positive margin means the shared-copy model assigns a higher summed log score than the alternative. These margins are descriptive because nearby alleles are correlated and the intervals were selected using related evidence.

## Reading the marker files

The program keeps the two marker files under `work/`. Their names and checksums appear in [the file inventory](outputs/files.tsv). Each row represents one aligned position. Coordinates and allele letters refer to the public biallelic reference. A dot means unavailable.

| Field | Meaning |
|---|---|
| `grid` | Discovery, earlier check or additional position outside both grids. |
| `status` | A forced allele follows from a modern homozygote under sharing. An inferred allele at two heterozygotes requires agreement of both selected modern copies in every run. Ambiguous, conflict and missing positions retain no proposed common allele. |
| `shared_candidate`, `italian_other`, `ashkenazi_other` | The conditional modern proposal and each participant's remaining allele. These columns use the modern pair only. |
| `erfurt`, `gp`, `observed` | The estimated medieval copies, posterior probability of the estimated genotype and directly observed AADR allele when available. |
| `italian_1`, `ashkenazi_1`, `triple_1` and repeats | Statistical copy estimates for the first run and the three selected alleles in participant order. Low-confidence calls remain visible for inspection. Scores use the specified masks. |

The [conditional tables](outputs/conditional_files.tsv) contain a separate reconstruction under the assumption that the three genotypes share one allele at each position. The column `common_if_shared` is populated only when exactly one allele is possible and the medieval genotype posterior reaches 0.90. The three remaining alleles then follow by subtraction. Positions ambiguous under the three genotypes stay unresolved even when the modern phase runs suggest a particular allele. The field `tv` identifies transversions. A directly observed medieval allele can derive from the other chromosome.

The files describe individual marker positions. Unmeasured bases, ambiguous sites and long-range phase remain uncertain. The verifier replays the chosen assignments and conditional sequences against the marker files when present. Without them it checks the compact counts, score differences, simulation totals and decisions.
