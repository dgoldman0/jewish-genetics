# Evidence and reproduction

## Input checks

The study reuses the observed autosomal allele calls from the [earlier eastern affinity study](../03_eastern_affinity/METHODS.md) on the Allen Ancient DNA Resource (AADR) v66.p1 GRCh37 grid. Its [input hashes](outputs/inputs.tsv) identify the archived data, sample list, extracted rows and marker grid. The [roster](outputs/roster.tsv) records dates, assay, damage, contamination fields, coverage, source and inclusion. The build verifies both array hashes, every included row's site and transversion counts, release assessments and assay. The comparison inherits the earlier published date and sequencing review. Unreported quality indicators remain missing.

The primary European samples include 29 shotgun genomes from medieval Poland and five 1240k capture genomes from [Shekshovo](https://doi.org/10.1016/j.cub.2022.11.036), dated 881–1216 CE across the five intervals. The cutoff applies to reported intervals, which can carry partial dating probability. The Santok date follows the [Polish study](https://doi.org/10.1186/s13059-023-03013-9) as recorded in the [prior review](../PLAN.md). We exclude the Polish interval ending in 1287 and Shekshovo intervals ending in 1259, 1397 and 1400. The 12 Jinan capture records span a broad range of dates. They supply an alternative genetic profile.

We repeat the analysis with the four combinations that retain one person from each of two first-degree Erfurt families, with the 1240k-only Erfurt records, and with shotgun calls substituted for three Erfurt people. The source checks use the earlier Polish quality restriction, six people from Gnezdovo instead of Poland, each Shekshovo omission, and additional reference populations in place of Jinan. The latter include three Kazakhstan records whose intervals end before 1250. Every comparison uses a common set of positions across all competitors in that comparison. Changing the reference can change coverage. The `polish` field denotes the Gnezdovo weight in that sensitivity check. The `extra` field denotes the weight on the third source named by the model and variation.

## Computation

At each available position we compute group allele frequencies, counting each called ancient person once. For a target T, the core C and references A and B, the statistic is the mean of (T − C)(A − B) across positions. The [registered reference pairs](DESIGN.md) produce 16 entries. The [contrast table](outputs/contrasts.tsv) records observed and predicted values, residuals and errors. The first five refer to western affinities, the sixth to Han relative to Mbuti, the next three to western checks and the last seven to the finer geographic comparison. All reported prediction errors per million multiply the root mean squared residual by one million.

We fit the six training entries by least squares on the triangle formed by the core and the two other sources. We also repeat with the five western entries alone. For a fixed Jinan weight, subtract its predicted contribution and scale the remaining triangle to the available weight. The point giving the smallest squared error lies in the interior or on one of three edges. We evaluate all three edges, including their endpoints. To assess uncertainty we delete each chromosome-specific 5 centimorgan block and recompute the fitted weights, predictions and difference in errors. For N positions, K blocks, block sizes n and differences d between deleted and overall estimates, the variance is the sum of (N/n − 1)d² divided by K. The [primary totals](outputs/blocks.tsv) separate transitions and transversions. Chromosome halves use weights fitted on one half to predict the other.

The simulation uses alternating [reference people](outputs/split.tsv) and a [noise covariance matrix](outputs/noise.tsv) estimated by deleting blocks from the observed difference relative to 69% core and 31% Poland. For each additional Jinan contribution, the alternative mixture of Poland and Shekshovo minimizes training error against that scenario. Its fitted coefficients can differ by marker set. We draw Gaussian errors for the 16 statistics jointly, refit each model on each simulated example, then score the seven reserved contrasts. The 140,000 draws represent conditional measurement uncertainty. They do not reproduce individual demography or unmeasured variation in reference populations. The two marker sets overlap.

## Reproduction

Run `python3 -B verify.py` from this directory with NumPy and SciPy for the compact checks. The verifier compares tracked source checksums, the selected rows, 114 fitted models, primary block deletions, an independent constrained optimizer, the fixed-weight grid, simulation counts and decisions. It also checks the plotted files. The archived raw arrays are needed only to rebuild the block totals, sensitivity comparisons and calibration moments.

For a full rebuild use the public arrays from the preceding study in its original directory. The workstation calculation took 6.9 seconds with peak memory of 1.12 GiB. The remaining steps run from the compact tables. The figure requires Matplotlib.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B build.py
python3 -B assess.py
python3 -B center.py
python3 -B figure.py
python3 -B verify.py
```
