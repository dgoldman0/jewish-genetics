# Study Design: `02_hap_roh_bottleneck`

## Objective

Measure runs of homozygosity (`ROH` across `4–8 cM`, `8–12 cM`, `12–20 cM`, and `>= 20 cM` bins) using official `hapROH` (Ringbauer et al. 2021) across 1348 CE Tàrrega, 14th-century Erfurt (`Erfurt-ME` and `Erfurt-EU`), 1190 CE Norwich, and non-Jewish medieval European controls to distinguish two remaining demographic models for the `ROQ7` ↔ `I14852` relative pair:

- **`H1` (Intact intermediate-bottleneck Western/Franco-Mediterranean family):** Both of `ROQ7`'s parents belonged to the same intermediate-bottleneck Franco-Mediterranean Jewish pool as `I14852`, yielding comparable `4–20 cM` ROH in `ROQ7` and `I14852` (elevated above non-Jewish medieval Europeans, and potentially intermediate between local Tàrrega and heavily bottlenecked core `Erfurt-ME`).
- **`H2b` (Cross-regional marriage in Tàrrega):** `ROQ7`'s father belonged to `I14852`'s French/`Erfurt-ME`-linked lineage and married a local Catalan/Mediterranean Jewish mother, producing an outbred offspring with **sharply suppressed `4–20 cM` ROH** in `ROQ7` paired with his `#1` Ashkenazi IBD and `Erfurt-ME` autosomal affinity.

Additionally, quantify how `I14852`'s `4–20 cM` founder-bottleneck ROH compares against core `Erfurt-ME` and `Erfurt-EU` peers, and measure the distribution of founder ROH across all eligible Tàrrega burials (`ROQ4`/`ROQ7`/`ROQ5` vs. `ROQ2`/`ROQ3`/`ROQ13`/`ROQ1`).

## Pre-Registered Scope and Methods

1. **Official `hapROH` (`v0.70`, Ringbauer et al. 2021) with official Zenodo `1000g1240khdf5` reference (`DOI: 10.5281/zenodo.4992532`, `5,008` global 1000 Genomes haplotypes on 1240k SNPs):**
   - Convert strictly public pseudo-haploid AADR 2M calls (`roquetes_11_called.npz`, `erfurt_norwich_50_aut.npz`, and non-Jewish medieval European controls from `tier1_full.npz`) into standard unpacked EIGENSTRAT (`geno`, `snp`, `ind`) matching exact 1240k coordinates and alleles.
   - Standard `hapROH` default parameters (`e_model="haploid"`, `p_model="EigenstratUnpacked"`, `readcounts=False`, `delete=False`, `output=False`, `chrs=range(1,23)`), keeping all ROH tracts `>= 4 cM` and summarizing standard bins: `[4, 8)`, `[8, 12)`, `[12, 20)`, `>= 20 cM`, total `>= 4 cM`, and total `4–20 cM` (short/medium founder-bottleneck ROH separating historical population size `N_e` from recent consanguinity).
2. **Cohorts analyzed (all individuals with `>= 250,000` 1240k SNPs, plus lower-coverage check on `I14852.AG`):**
   - **1348 CE Tàrrega (`7` individuals `>= 340k` 2M SNPs):** `ROQ4`, `ROQ2`, `ROQ3`, `ROQ13`, `ROQ5`, `ROQ7`, `ROQ1` (plus `ROQ11` flagged as below-threshold sensitivity check).
   - **14th-century Erfurt (`22` unique individuals + separate `.AG` / `.TW` / `.AG.TW` / `.SG` technical replicates = `29` rows):** All `13` `Erfurt-ME` individuals (including `I14852.AG`, `I14852.TW`, `I14852.AG.TW`) and all `11` `Erfurt-EU` individuals (`>= 350k` 2M SNPs, plus `I14738`, `I14740`, `I14847` `.AG` vs. `.SG` replicates).
   - **1190 CE Norwich (`3` high-coverage siblings):** `SB604.SG`, `SB605.SG`, `SB676.SG`.
   - **Non-Jewish medieval European negative controls (`10` high-coverage genomes):** Medieval Germany (`SWG001`, `SWG002`, `SWG006`), Medieval Italy (`R53`, `R55`, `R60`, `R63`), Medieval Spain (`I7499`), Medieval UK (`VK166`, `cambridgeshire1155`).
3. **Coverage-downsampled ROH sensitivity check:**
   - Because `ROQ7` (`~375k` 1240k SNPs) sits near the standard `hapROH` `400k`-SNP recommendation, downsample high-coverage benchmarks (`ROQ4`, `ROQ2`, `ROQ3`, `I14852.AG.TW`, `I13867.AG`, `I14903.AG`, `I13863.AG.TW`, `I14738.SG`) to **`ROQ7`'s exact 1240k SNP count (`~375k` SNPs, `3` seeds each)** to verify zero coverage bias in `4–20 cM` ROH recovery for `ROQ7`.
4. **Effective population size (`N_e`) MLE estimation:**
   - Fit the standard `hapROH` maximum-likelihood `N_e` estimator (`MLE_ROH_Ne`) on `4–20 cM` ROH for Tàrrega (`all` and subclusters), `Erfurt-ME` (with and without `I14852`), `Erfurt-EU`, `Norwich`, and non-Jewish medieval Europeans.

## Hard Validation Gates

1. **AADR v66.p1 `ROH > 20 cM` calibration gate:** Computed `>= 20 cM` ROH across Erfurt individuals must match AADR v66.p1 published `> 20 cM` ROH values (`I14739 ~ 78 cM`, `I13866 ~ 69 cM`, `I14736 ~ 48 cM`, `I14738 ~ 47 cM`, `I13869 ~ 32 cM`, `I14741 ~ 27 cM`, `I14903 ~ 23 cM`, and `I14852 = 0 cM`) with Pearson `r > 0.98`.
2. **Technical replicate concordance gate:** `.AG` vs. `.SG` (`I14738`, `I14740`, `I14847`) and `.TW` vs. `.AG.TW` (`I14852`, `I13863`, `I14741`, `I14897`) must agree cleanly on `4–20 cM` ROH totals.
3. **Negative control gate:** Non-Jewish medieval European controls must show near-zero `4–20 cM` founder ROH relative to Erfurt and Norwich medieval Jewish cohorts.
4. **Strict public-data boundary:** Zero private genotypes or personal identifiers loaded, stored, or emitted.
