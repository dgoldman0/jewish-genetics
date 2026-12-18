# Study 4: Four-Way Medieval European Jewish Stratification, Cladality, and Pool-versus-Split Audit (`04_medieval_jewish_strata`)

## Summary

This study evaluates internal genetic stratification across both 1348 CE Tàrrega (`PRJEB107193`, `n = 11`) and 14th-century Erfurt (`PRJEB53475` / `PRJEB106907` / `AADR v66.p1`, `n = 24` analyzable burials), anchored against 1190 CE Norwich (`PRJEB55223`, `n = 3`) and `467` public ancient/modern reference genomes from `AADR v66.p1` across `1,145,078` unambiguous autosomal SNPs (`209,767` transversions). Using `1,460` official `ADMIXTOOLS 8.0.2` runs (`208` `qpWave` + `1,252` rotating and canonical `qpAdm` models across all SNPs, transversions only, and strict `allsnps: NO`), block-jackknife Hudson `F_ST`, `5 × 5` cross-stratum diploid `ancIBD >= 8 cM`, and stratified `hapROH` `MLE_ROH_Ne`, we compare the pre-registered four-stratum design (`Tarrega_Iberian`, `Tarrega_West`, `Erfurt_ME_core`, `Erfurt_EU`, plus standalone `Erfurt_I14852` and nested three-stratum `Western_Bridge`) against pooled cohort treatments.

The evidence separates into two distinct temporal layers:

1. **Deep ancestry layer (`ADMIXTOOLS 8.0.2` `qpWave` & `qpAdm`):** Across deep Paleolithic–Bronze Age and proximal regional outgroups (`R16_deep`, `R22_highres`, `R21_strict`), a two-stream (`rank 1`) model fits all five strata jointly (`Tarrega_Iberian`, `Tarrega_West_noROQ7`, `Erfurt_I14852`, `Erfurt_ME_core`, `Erfurt_EU`: `R22` all `p = 0.178`, TV `p = 0.152`). `Erfurt_EU` stands sharply apart from every Western/Mediterranean Jewish stratum (`Erfurt_ME_core` vs. `Erfurt_EU`: `R22` all `p = 3.97 × 10^-45`, TV `p = 1.16 × 10^-19`), passing a four-way `Lebanon_Roman (29.0% ± 6.4%) + Italy_Medieval (39.9% ± 9.1%) + Poland_EarlySlav (28.1% ± 3.4%) + Han (3.0% ± 0.6%)` model (`p = 0.057` all, `p = 0.335` TV). The North African estimate of 0.7% ± 1.3% comes from a separate five-source fit (p = 0.0026). The four western groups have small Han coefficients in that exploration. Within this Mediterranean cluster, `Tarrega_West` (including zero-kinship `ROQ4+ROQ5`), `Erfurt_I14852`, and `Erfurt_ME_core` are jointly cladal (`R22` `rank 0` all `p = 0.247`, TV `p = 0.389`), with a modest divergence separating `Tarrega_Iberian` from `Erfurt_ME_core` (`R22` all `p = 0.022`, TV `p = 0.049`; `Tarrega_Iberian` carries `~10%` lower Levantine and `+7.4%` higher Iberian / `+2.5%` higher North African point estimates than `Tarrega_West`, `f4(Mbuti, Guanche; Tarrega_West, Tarrega_Iberian)` TV `Z = +2.87`, `qpWave p = 0.467` all / `0.744` TV).
2. **Recent demographic & haplotype layer (`ancIBD >= 8 cM`, Hudson `F_ST`, `hapROH` `MLE_ROH_Ne`):** Over medieval timescales (~500–1,000 years), all four strata separate clearly. Inside 1348 CE Tàrrega, `Tarrega_West` (`ROQ4, ROQ5, ROQ7`) and `Tarrega_Iberian` (`ROQ2, ROQ3, ROQ13`) show measurable allele-frequency differentiation (`F_ST = 0.00749 ± 0.00195` all, `0.00868 ± 0.00327` TV), and `Tarrega_West` shares `5.1×` more diploid `ancIBD >= 8 cM` with `Erfurt_ME_core` (`17.76 cM`, `63.9%` of pairs) than with its own cemetery neighbors `Tarrega_Iberian` (`3.51 cM`, `0.00 cM >= 12 cM`). `Erfurt_I14852` shares the identical `17.50 cM` rate with `Erfurt_ME_core`, `3.75×` below within-`Erfurt_ME_core` sharing (`65.74 cM`, `98.5%` of pairs). Stratified `hapROH` (`4–20 cM`) separates `Erfurt_ME_core` (`N_e = 951 [755–1,222]`) from `Western_Bridge` (`ROQ4, ROQ5, ROQ7, I14852`; `N_e = 2,348 [1,299–4,890]`) and `Tarrega_West` (`N_e = 2,641 [1,299–6,655]`) with non-overlapping 95% profile-likelihood confidence intervals.
3. **Methodological QC finding on 1190 CE Norwich:** Auditing all `49` reference and target groups revealed a `-4.4%` transition-specific allele-frequency bias unique to non-UDG `Norwich_1190` `.SG` genomes in `AADR v66.p1` (`p0_ti = 0.1527` vs. `p0_tv = 0.1963`; all `48` other groups stay within `±0.66%`). Restricting `Norwich_1190` to transversions removes the all-SNP `qpWave`/`qpAdm` collapse (`p ~ 10^-119` → `R16` TV `p = 0.143` vs. `Tarrega_West` and `0.115` vs. `Erfurt_I14852`), yielding Mediterranean Jewish proportions (`52.7 ± 6.0%` Levantine, `38.5 ± 4.9%` Western European, `8.7 ± 2.8%` North African) alongside severe founder drift (`N_e = 707 [475–1,113]`, TV `F_ST = 0.072–0.083`).

---

## 1. Validation Gates and Reference-Panel QC

All `5` public archive checksums and `467` selected `AADR v66.p1` genomes are documented in [`outputs/inputs.tsv`](outputs/inputs.tsv) and [`outputs/aadr_source_roster.tsv`](outputs/aadr_source_roster.tsv).

- **Gate 1 (Extraction fidelity):** Comparing independently unpacked `AADR v66.p1` `2M.geno.zst` calls against the public 50-row Erfurt/Norwich reference grid verified `1.000000` exact allele identity and `1.000000` missingness concordance on `I14852.AG.TW` (`699,050` SNPs), `I14738.SG` (`1,108,937` SNPs), and `SB604.SG` (`1,059,267` SNPs).
- **Gate 2 (Capture-vs.-shotgun symmetry on `I14738`, `I14740`, `I14847`):** Direct `f4(Mbuti, Outgroup; Erfurt_EU_SG_3, Erfurt_EU_AG_3)` remained within `|Z| <= 2.07` across all `17` tested outgroups and sources (`Han Z = -0.29`, `Turkey_N Z = -0.03`, `Lebanon_Roman Z = -0.13`). On `qpWave`, the three replicate pairs showed minor all-SNP dispersion (`R16 p = 0.026`, `R22 p = 0.021`) and passed cleanly on transversions (`R16 p = 0.370`, `R22 p = 0.286`), reinforcing transversion replication for every key test.
- **Gate 3.** The Erfurt-EU four-source model fits at the registered threshold on all markers (p = 0.057) and transversions (p = 0.335). The eastern European component agrees with [Waldman et al.](https://doi.org/10.1016/j.cell.2022.11.002). Their formal models found no support for an additional East Asian component. Our 3.0% ± 0.6% Han coefficient depends on the model. The [matched-marker comparison](../../medieval_jewish_diaspora/02_eastern_ashkenaz/README.md) leaves its historical source open. The Mediterranean three-source fit for core Erfurt-ME gives p = 0.150 and 0.441.
- **Transition-damage audit across `49` populations:** `48 / 49` groups exhibit `|p0_ti - p0_tv| <= 0.0066`; `Norwich_1190` alone exhibits `-0.0436` (`p0_ti = 0.1527`, `p0_tv = 0.1963`), restricting valid Norwich allele-frequency comparisons to transversions.

---

## 2. Two-Layer Structure: Deep Cladality (`qpWave`) vs. Recent Demographic Divergence (`ancIBD`, `F_ST`)

Full outputs are tabulated in [`outputs/qpwave_pairwise.tsv`](outputs/qpwave_pairwise.tsv), [`outputs/qpwave_ranks.tsv`](outputs/qpwave_ranks.tsv), [`outputs/strata_cross_ancibd_matrix.tsv`](outputs/strata_cross_ancibd_matrix.tsv), and [`outputs/strata_fst_and_f3.tsv`](outputs/strata_fst_and_f3.tsv).

| Stratum Pair | `qpWave` `R22` All `p` | `qpWave` `R22` TV `p` | Background `ancIBD >= 8 cM` (`% >= 8 cM`) | Hudson `F_ST` All (± SE) | Hudson `F_ST` TV (± SE) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`Tarrega_Iberian` vs. `Tarrega_West`** | `0.467` | `0.744` | **`3.51 cM`** (`33.3%`, `0.00 cM >= 12`) | **`0.00749 ± 0.00195`** | **`0.00868 ± 0.00327`** |
| `Tarrega_Iberian` vs. `Tarrega_West_noROQ7` | `0.238` | `0.711` | — | `0.00395 ± 0.00236` | `0.00380 ± 0.00411` |
| **`Tarrega_Iberian` vs. `Erfurt_ME_core`** | **`0.0218`** | **`0.0493`** | **`5.20 cM`** (`36.1%`) | **`0.01411 ± 0.00138`** | **`0.01403 ± 0.00260`** |
| **`Tarrega_West` vs. `Erfurt_ME_core`** | `0.577` | `0.753` | **`17.76 cM`** (`63.9%`, `6.64 cM >= 12`) | `0.00755 ± 0.00151` | **`0.00338 ± 0.00291`** |
| `Tarrega_West_noROQ7` vs. `Erfurt_ME_core` | `0.340` | `0.835` | — | `0.00706 ± 0.00196` | `-0.00160 ± 0.00374` |
| **`Tarrega_West_noROQ7` vs. `Erfurt_I14852`** | **`0.161`** | **`0.335`** | **`8.64 cM`** (`50.0%`, excl. `ROQ7`) | — (`n = 1`) | — (`n = 1`) |
| `Erfurt_I14852` vs. `Erfurt_ME_core` | `0.325` | `0.155` | **`17.50 cM`** (`91.7%`) | — (`n = 1`) | — (`n = 1`) |
| `Tarrega_Iberian` vs. `Erfurt_I14852` | **`0.0289`** | `0.0922` | `9.17 cM` (`33.3%`) | — (`n = 1`) | — (`n = 1`) |
| **`Erfurt_ME_core` vs. `Erfurt_EU`** | **`3.97e-45`** | **`1.16e-19`** | **`8.53 cM`** (`47.7%`) | **`0.01281 ± 0.00073`** | **`0.01141 ± 0.00135`** |
| `Tarrega_Iberian` vs. `Erfurt_EU` | **`2.30e-33`** | **`1.90e-12`** | `2.67 cM` (`27.3%`) | `0.01245 ± 0.00129` | `0.01325 ± 0.00220` |
| `Tarrega_West` vs. `Erfurt_EU` | **`1.05e-21`** | **`6.80e-05`** | `6.79 cM` (`51.5%`) | `0.01052 ± 0.00141` | `0.01068 ± 0.00245` |
| Within-stratum baselines | — | — | `ErfME 65.7`, `ErfEU 42.1`, `TarIbe 8.8*`, `TarW 2.7` | — | — |

*\*Within-`Tarrega_Iberian` background excludes 4th-degree pair `ROQ2 × ROQ13` (`252.6 cM`; `90.05 cM` included).*

![Pairwise qpWave Cladality versus Cross-Stratum Diploid ancIBD and Hudson F_ST](figures/fig1_qpwave_cladality_and_strata_ibd.png)

### Four-Stratum vs. Nested Three-Stratum Assessment
- **Support for maintaining the four-stratum split over pooling:** Pooling Tàrrega merges a subgroup sharing `17.76 cM` IBD with `Erfurt_ME_core` and near-zero TV `F_ST` (`0.0034`; `-0.0016` excluding `ROQ7`) together with a subgroup sharing `5.20 cM` IBD and `F_ST = 0.0140` TV (`5.4 SD` above zero). Similarly, pooling `Erfurt-ME` merges `I14852` (`17.50 cM` to `Erfurt_ME_core`) into a tightly bottlenecked core averaging `65.74 cM` internally.
- **Relationship between `Tarrega_West` and `Erfurt_I14852` (`Western_Bridge`):** On deep `qpWave`, zero-kinship `Tarrega_West_noROQ7` (`ROQ4, ROQ5`) and `Erfurt_I14852` are cladal (`R22` all `p = 0.161`, TV `p = 0.335`), and both show the exact same `~17.5–17.8 cM` mean `ancIBD` drop relative to `Erfurt_ME_core`. Retaining `Tarrega_West` and `Erfurt_I14852` as distinct analytical units preserves geographic provenance and accounts for single-genome variance on `I14852`; `Western_Bridge` simultaneously provides a valid nested three-stratum demographic grouping (`N_e = 2,348`) distinct from `Erfurt_ME_core` (`N_e = 951`), `Tarrega_Iberian`, and `Erfurt_EU`.

---

## 3. Unified `qpAdm` Ancestry Modeling and Pool-versus-Split Audit

Full `qpAdm` results (`1,168` stratum models + `84` individual Tàrrega models) and stratified `hapROH` `MLE_ROH_Ne` estimates are stored in [`outputs/qpadm_models.tsv`](outputs/qpadm_models.tsv), [`outputs/qpadm_tarrega_indiv.tsv`](outputs/qpadm_tarrega_indiv.tsv), and [`outputs/strata_roh_ne_split_vs_pool.tsv`](outputs/strata_roh_ne_split_vs_pool.tsv).

The table names the primary fit for each row. For the three-source fits, the Polish and Han columns give ancillary estimates from models with additional sources. Those coefficients cannot be added to the three primary weights. The last row reports only the four sources in the Erfurt-EU fit.

| Target Stratum | Primary Model (`all` unless noted) | `p` (All / TV) | Levantine (`Lebanon_Roman`) | Western / Italian (`Spain_LA` or `Italy_Med`) | North African (`Guanche`) | Slavic (`Poland_EarlySlav`) | Han reference | `hapROH` `4–20 cM` `N_e` [95% CI] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Tarrega_Iberian` (`n = 3`)** | `CANON_3way_LevIbeGua` | `0.649 / 0.813` | `51.6 ± 3.8%` | `39.1 ± 3.2%` (`Spain_LA`) | **`9.2 ± 1.8%`** | `~0%` (`-4.1 ± 6.3%`) | `-0.2 ± 0.8%` | `1,972 [1,056–4,330]` |
| *`Tarrega_Pooled` (`n = 7`)* | `CANON_3way_LevIbeGua` | `0.308 / 0.918` | `57.0 ± 2.7%` | `35.1 ± 2.3%` (`Spain_LA`) | `7.9 ± 1.4%` | `~0%` (`-5.5 ± 4.9%`) | `0.2 ± 0.6%` | `2,174 [1,397–3,637]` |
| **`Tarrega_West` (`n = 3`)** | `CANON_3way_LevIbeGua` | `0.338 / 0.723` | **`61.6 ± 4.1%`** | `31.7 ± 3.6%` (`Spain_LA`) | `6.7 ± 2.0%` | `~0%` (`-7.7 ± 7.2%`) | `0.4 ± 1.0%` | **`2,641 [1,299–6,655]`** |
| `Tarrega_West_noROQ7` (`n = 2`) | `CANON_3way_LevIbeGua` | `0.215 / 0.544` | `64.4 ± 4.5%` | `28.2 ± 3.9%` (`Spain_LA`) | `7.3 ± 2.1%` | `~0%` (`-10.9 ± 8.4%`) | `-0.1 ± 1.1%` | — |
| `Western_Bridge` (`n = 4`) | `CANON_3way_LevIbeGua` | `0.082 / 0.503` | `60.5 ± 3.4%` | `34.0 ± 2.9%` (`Spain_LA`) | `5.5 ± 1.8%` | `~0%` (`-2.0 ± 6.7%`) | `0.2 ± 0.8%` | **`2,348 [1,299–4,890]`** |
| **`Erfurt_I14852` (`n = 1`)** | `CANON_3way_LevIbeGua` | `0.039 / 0.332` | `57.2 ± 6.3%` | `41.2 ± 5.0%` (`Spain_LA`) | `1.6 ± 3.0%` | `11.0 ± 10.4%` | `0.0 ± 1.4%` | `1,753 [671–7,072]` |
| **`Erfurt_ME_core` (`n = 12`)** | `STRICT_3way_LevIbeGua` | `0.150 / 0.441` | `58.9 ± 3.2%` | `36.1 ± 2.7%` (`Spain_LA`) | `5.1 ± 1.5%` | `5.1 ± 4.7%` | `0.4 ± 0.6%` | **`951 [755–1,222]`** |
| *`Erfurt_ME_Pooled` (`n = 13`)* | `CANON_3way_LevIbeGua` | `0.002 / 0.038` | `58.1 ± 2.7%` | `35.7 ± 2.3%` (`Spain_LA`) | `6.2 ± 1.2%` | `6.2 ± 4.8%` | `0.1 ± 0.6%` | `986 [786–1,263]` |
| `Norwich_1190` (`n = 3`, TV) | `CANON_3way_LevIbeGua` (TV) | `— / 0.002` | `52.7 ± 6.0%` | `38.5 ± 4.9%` (`Spain_LA`) | `8.7 ± 2.8%` | `26.7 ± 11.6%` | `1.2 ± 13.1%` | `707 [475–1,113]` |
| **`Erfurt_EU` (`n = 11`)** | `HAN_4way_LevItaSlaHan` | **`0.057 / 0.335`** | `29.0 ± 6.4%` | `39.9 ± 9.1%` (`Italy_Med`) | — | **`28.1 ± 3.4%`** | **`3.0 ± 0.6%`** | `1,443 [1,074–2,004]` |

- **Proxy sensitivity (`Italy_Medieval` vs. `Spain_LateAntiquity`):** On `CANON_3way_LevItaGua`, `Tarrega_West` (`p = 0.804` all, `STRICT p = 0.921` all / `0.959` TV) and `Erfurt_ME_core` (`STRICT p = 0.128`) take identical point estimates (`25.6% / 63.1% / 11.3%` vs. `23.7% / 65.4% / 11.0%`), reflecting the Imperial/Medieval Central Italian share of East Mediterranean ancestry; substituting `Spain_LateAntiquity` improves fit on `Tarrega_Iberian` (`p = 0.160` → `0.649`), aligning with a modest Iberian shift in `Tarrega_Iberian`. Note that on transversions alone (`209,767` SNPs), `Tarrega_Iberian` (`54.7 ± 5.7%` Lev, `37.4 ± 4.8%` Ibe, `7.9 ± 2.6%` Gua) and `Tarrega_West` (`54.7 ± 6.4%` Lev, `36.0 ± 5.4%` Ibe, `9.2 ± 3.1%` Gua) overlap within 1 SE; the within-Tàrrega ancestry-proportion gradient is modest (`~1.5–1.9 SE` on all SNPs), paired with substantial within-Tàrrega demographic separation (`ancIBD`, `F_ST`, `272`-AJ IBD).

![Official qpAdm Ancestry Proportions and Stratified hapROH MLE_ROH_Ne](figures/fig2_qpadm_four_strata_and_pool_bias.png)

---

## 4. Complete Classification of All `11` 1348 CE Tàrrega Burials

Combining Study 1 leave-one-out `f4` statistics, Study 3 imputed `ancIBD`, and Study 4 individual `qpWave`/`qpAdm` ([`outputs/tarrega_all11_classification.tsv`](outputs/tarrega_all11_classification.tsv), [`outputs/qpwave_tarrega_indiv.tsv`](outputs/qpwave_tarrega_indiv.tsv), [`outputs/qpadm_tarrega_indiv.tsv`](outputs/qpadm_tarrega_indiv.tsv)):

| Burial | `2M` SNPs | `Erfurt_ME` vs. `EU` `Z` (Study 1) | `TarWest` vs. `TarIbe` LOO `Z` | Mean `ancIBD` to `Erfurt_ME_core` | `qpWave` `p` vs. `Erfurt_ME_core` | Individual `qpAdm` (`Lev / Ibe / Gua`, `p`) | Stratum Assignment |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`ROQ7`** | `411,160` | `+5.11` (TV `+3.35`) | `+2.75` | **`35.5 cM`** *(excl. `I14852`)* | `0.583` | `49% / 48% / 3%` (`p = 0.65`) | **`Tarrega_West`** |
| **`ROQ4`** | `1,028,957` | `+4.65` (TV `+3.80`) | `+0.87` | **`10.5 cM`** | `0.280` | `67% / 28% / 6%` (`p = 0.05`) | **`Tarrega_West`** |
| **`ROQ1`** | `344,940` | `+3.43` (TV `+1.00`) | `+1.32` | **`9.8 cM`** | `0.586` (TV `0.765`) | `62% / 25% / 13%` (`p = 0.27`) | **`Tarrega_West` (assigned)** |
| **`ROQ5`** | `515,182` | `+2.27` (TV `+1.86`) | `-0.42` | `7.3 cM` | `0.031` (TV `0.173`) | `63% / 28% / 10%` (`p = 0.27`) | **`Tarrega_West` (borderline)** |
| **`ROQ2`** | `1,011,267` | `+1.36` (TV `+0.32`) | `-2.87` | `3.1 cM` | `0.093` | `55% / 39% / 6%` (`p = 0.21`) | **`Tarrega_Iberian`** |
| **`ROQ3`** | `873,593` | `+1.71` (TV `+0.54`) | `-1.25` | `6.0 cM` | `0.048` (TV `0.028`) | `49% / 40% / 11%` (`p = 0.78`) | **`Tarrega_Iberian`** |
| **`ROQ13`** | `663,725` | `+1.08` (TV `+2.35`) | `-5.20` | `6.5 cM` | `0.030` | `51% / 36% / 13%` (`p = 0.11`) | **`Tarrega_Iberian`** |
| `ROQ10` | `76,676` | `+0.83` (TV `+0.72`) | `-3.39` | — | `0.735` | — | `Tarrega_Iberian` *(low-cov)* |
| `ROQ12` | `103,268` | `+0.09` (TV `+0.22`) | `-2.10` | — | `0.463` | — | `Tarrega_Iberian` *(low-cov)* |
| `ROQ11` | `210,440` | `+3.22` (TV `+1.33`) | `-2.42` | — | `0.345` | — | *Ambiguous (low-cov)* |
| `ROQ15` | `111,302` | `+1.34` (TV `+0.77`) | `-0.95` | — | `0.776` | — | *Ambiguous (low-cov)* |

![Classification of All 11 1348 CE Tàrrega Burials](figures/fig3_tarrega_all11_classification.png)

---

## 5. Reproducibility and Verification

Run the standalone verification suite locally:

```bash
python3 tarrega_erfurt_kinship/04_medieval_jewish_strata/verify.py
```

All `7` verification suites audit public-data hygiene, provenance checksums, `AADR v66.p1` source rosters, Gate 2 capture-technology controls, official `ADMIXTOOLS 8.0.2` `qpWave` cladality and multi-group rank outputs, rotating and canonical `qpAdm` models (all SNPs, transversions only, and strict `allsnps: NO`), `5 × 5` cross-stratum `ancIBD`, Hudson `F_ST`, stratified `hapROH` `MLE_ROH_Ne`, all-11 Tàrrega classification, and all six rendered PDF/PNG figures.
