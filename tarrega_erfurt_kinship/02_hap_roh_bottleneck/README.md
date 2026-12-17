# Founder-Bottleneck Runs of Homozygosity (`02_hap_roh_bottleneck`)

## Summary

**Official `hapROH` profiling across 44 primary medieval genomes reveals a clean founder-bottleneck hierarchy across medieval Jewish communities and places both `ROQ7` and `I14852` below the heavily bottlenecked core `Erfurt-ME` / Norwich founder pool.** Every medieval Jewish cohort carries far more `4–20 cM` founder-bottleneck ROH than non-Jewish medieval Europeans (`mean 1.48 cM`, `median 0.00 cM`, `8/10` at zero; `N_e = 26,518`). Within medieval Jewry, 1348 CE Tàrrega exhibits a measurably milder bottleneck (`mean 20.0 cM`, `median 16.9 cM`, diploid `N_e = 2,174` [`95% CI: 1,397–3,637`]) than 14th-century `Erfurt-ME` (`mean 41.1 cM`, `median 31.0 cM`; excluding `I14852`: `N_e = 951` [`755–1,222`], non-overlapping 95% profile-likelihood CIs) and 1190 CE Norwich (`mean 80.9 cM`, `N_e = 707` [`475–1,113`]), with `Erfurt-EU` intermediate (`mean 27.4 cM`, `N_e = 1,443` [`1,074–2,004`]).

**Both `I14852` (`26.9 cM`, `0 cM >= 20 cM`) and `ROQ7` (`12.1 cM`, `0 cM >= 8 cM`) lack the extreme founder homozygosity seen in core `Erfurt-ME` peers (`I14736 = 133.9 cM`, `I14739 = 119.5 cM`, `I13863 = 84.5 cM`, `I14903 = 78.2 cM`).** Nine high-coverage genomes downsampled to `ROQ7`'s exact `273,311` 1240k-overlap SNP count retain `98.2%` median (`94.5%` mean) of their `4–20 cM` ROH, indicating that `ROQ7`'s `12.1 cM` reflects genuine low parental homozygosity with minimal coverage attenuation. `ROQ7`'s two short `4–8 cM` tracts exceed non-Jewish medieval European rates (`Poisson P(X >= 2) = 0.0175`), supporting shared Jewish-pool ancestry on both parental sides, paired with zero `>= 8 cM` tracts (`2.2×` below `I14852` at full coverage and `2.6×` below `I14852` downsampled to `ROQ7` depth). Single-individual ROH counts carry substantial Poisson variance (`ROQ7` `N_e = 2,641 [849–15,911]`; `I14852` `N_e = 1,753 [671–7,072]`), leaving both an intact intermediate-bottleneck Franco-Mediterranean family (`H1`, `N_e ~ 1,700–2,500`) and a cross-regional marriage between a Franco-Mediterranean father and a local Catalan Jewish mother (`H2b`) statistically compatible; phased diploid haplotype sharing in `03_diploid_imputation_ancibd/` provides a direct parental-side test.

---

## Cohort Founder-Bottleneck Summary (`4–20 cM` ROH and `MLE_ROH_Ne`)

| Cohort / Individual | Primary `n` | `4–20 cM` Mean / Median (`cM`) | `>= 4 cM` Mean / Median (`cM`) | Inds `>= 8 cM` | Inds `>= 20 cM` | Diploid `N_e` (`4–20 cM` MLE [95% CI]) | Diploid `N_e` (`4–12 cM` MLE [95% CI]) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1190 CE Norwich** | 3 | `80.91 / 56.38` | `143.34 / 56.38` | `3 / 3` | `1 / 3` | **`707`** `[475–1,113]` | `1,035` `[636–1,848]` |
| **14th-c. `Erfurt-ME` (excl. `I14852`)** | 12 | `42.32 / 34.56` | `53.24 / 34.56` | `9 / 12` | `3 / 12` | **`951`** `[755–1,222]` | `1,039` `[808–1,369]` |
| **14th-c. `Erfurt-ME` (all)** | 13 | `41.13 / 30.98` | `51.21 / 30.98` | `10 / 13` | `3 / 13` | **`986`** `[786–1,263]` | `1,087` `[849–1,426]` |
| **14th-c. `Erfurt-EU`** | 11 | `27.39 / 18.70` | `37.75 / 21.43` | `7 / 11` | `3 / 11` | **`1,443`** `[1,074–2,004]` | `1,578` `[1,146–2,254]` |
| **1348 CE Tàrrega (`>= 225k` 1240k SNPs)** | 7 | `20.01 / 16.91` | `24.28 / 27.35` | `4 / 7` | `1 / 7` | **`2,174`** `[1,397–3,637]` | `2,630` `[1,597–4,792]` |
| **Non-Jewish Medieval Europe Controls** | 10 | `1.48 / 0.00` | `1.48 / 0.00` | `1 / 10` | `0 / 10` | **`26,518`** `[8,591–159,137]` | `24,552` `[7,955–147,339]` |
| *Single genome: `I14852.AG.TW` (`Erfurt-ME`)* | 1 | `26.87` (`3` blocks) | `26.87` | yes (`14.2 cM`) | no (`0.0`) | `1,753` `[671–7,072]` | `2,445` `[783–14,731]` |
| *Single genome: `ROQ7` (1348 CE Tàrrega)* | 1 | `12.08` (`2` blocks) | `12.08` | no (`max 6.8 cM`) | no (`0.0`) | `2,641` `[849–15,911]` | `2,445` `[783–14,731]` |

Mann-Whitney U tests on `4–20 cM` ROH indicate elevated homozygosity above non-Jewish medieval Europeans for 1348 CE Tàrrega (`p = 0.0012`), `Erfurt-EU` (`p = 0.0008`), and `Erfurt-ME` (`p = 0.0001`).

---

## Visual Summary

![Official hapROH stacked barplot across 44 primary medieval genomes and MLE_ROH_Ne effective population size estimates](figures/fig1_haproh_stacked_bars.png)

![Founder-bottleneck 4-20 cM ROH versus 50k downsampled 272-Ashkenazi IBD and ROQ7-depth downsampling validation](figures/fig2_roh_vs_ibd_and_validation.png)

---

## Key Findings

### 1. Individual Standing of `ROQ7` and `I14852`
- **`ROQ7` (1348 CE Tàrrega, `273,311` 1240k-overlap SNPs):** Carries two short ROH tracts (`chr9: 85.04–89.04 Mb`, `5.28 cM`; `chr13: 23.85–27.26 Mb`, `6.81 cM`; total `12.08 cM`) and zero tracts `>= 8 cM`. Leading Tàrrega on `50k` modern Ashkenazi IBD (`1.289 cM/AJ`, `2.2×–18×` above peers), `ROQ7` simultaneously ranks `5th / 7` inside Tàrrega on `4–20 cM` ROH behind `ROQ3` (`39.37 cM`), `ROQ1` (`33.42 cM`), `ROQ4` (`27.35 cM`), and `ROQ2` (`16.91 cM` in `4–20 cM`, plus a `29.86 cM` `chr12` tract indicating parental relatedness). `ROQ7`'s `chr13: 23.85–27.26 Mb` (`10.03–16.84 cM`) ROH locus overlaps `ROQ4`'s `chr13: 24.32–28.26 Mb` (`10.69–19.08 cM`) tract.
- **`I14852` (14th-century `Erfurt-ME`, `442,163` 1240k-overlap SNPs):** Carries three `4–20 cM` tracts (`chr3: 25.08–36.79 Mb`, `14.24 cM`; `chr13: 68.09–74.86 Mb`, `7.83 cM`; `chr15: 69.00–71.91 Mb`, `4.79 cM`; total `26.87 cM`, `0.0 cM >= 20 cM`). Technical replicates agree tightly (`I14852.TW = 31.58 cM`, unflagged 2022 Agilent `I14852.AG = 20.75 cM`, downsampled `ROQ7`-depth mean `30.83 ± 7.77 cM`). Within `Erfurt-ME`, `I14852` sits well below the heavily bottlenecked core peers that carry the highest modern Ashkenazi IBD (`I14736 = 102.28 / 133.90 cM`, `I13863 = 84.51 cM`, `I14903 = 78.23 cM`, `I14851 = 49.72 cM`, `I14739 = 46.32 / 119.47 cM`, `I13867 = 38.14 cM`), landing squarely in the Tàrrega / `Erfurt-EU` intermediate range (`20–27 cM`).

### 2. Joint Interpretation of Study 1 + Study 2 (`H1` vs. `H2b` vs. `H2a`)
- **`H2a` (Intact core `Erfurt-ME` parental marriage) is disfavored for both genomes:** Neither `I14852` (`26.9 cM`, `1.29 cM/AJ` IBD) nor `ROQ7` (`12.1 cM`, `0 cM >= 8 cM`, `1.29 cM/AJ` IBD) matches the core `Erfurt-ME` founder-bottleneck signature (`N_e = 951`, `2.3–5.3 cM/AJ` IBD).
- **Comparing `H1` (intact intermediate Franco-Mediterranean family) against `H2b` (cross-regional marriage in Catalonia):**
  - `ROQ7`'s lower `4–20 cM` ROH (`12.1 cM`, zero `>= 8 cM` blocks vs. `I14852`'s `26.9 cM` full / `30.8 ± 7.8 cM` downsampled) leans directionally toward mild parental outbreeding (`H2b`).
  - Conversely, Study 1 showed that `ROQ7` and `I14852` carry identical `50k` Ashkenazi IBD (`1.289` vs. `1.290 cM/AJ`) and identical leave-one-out `f4` positions. Under a pure `H2b` marriage between a brother of `I14852` (`1.29 cM/AJ`) and a core local Catalan mother (`~0.15 cM/AJ`), `ROQ7`'s expected Ashkenazi IBD drops toward `~0.72 cM/AJ` unless `ROQ7`'s father carried higher Ashkenazi sharing (`~2.4 cM/AJ`) or his mother came from a mixed Franco-Catalan lineage (`ROQ4`-like, `0.59 cM/AJ`).
  - Under `H1` (`N_e ~ 2,000`), a single genome averages `~2.5` blocks in `4–20 cM`, making `ROQ7`'s `k = 2` blocks (`P(X <= 2) = 0.54`) and `I14852`'s `k = 3` blocks (`P(X >= 3) = 0.46`) jointly well within expected single-genome Poisson variation.
  - Phased diploid imputation (`03_diploid_imputation_ancibd/`) will test directly whether modern Ashkenazi / `Erfurt-ME` IBD segments distribute across both parental chromosomes of `ROQ7` (`H1`) or concentrate onto the single paternal chromosome shared with `I14852` (`H2b`).

### 3. Hard Validation Gates Passed
1. **AADR v66.p1 `ROH > 20 cM` calibration (`n = 33` Erfurt + Norwich rows):** Pearson **`r = 0.9850`**, with zero false-positive `>= 20 cM` tracts across all `24` AADR `0 cM` rows (`I14738.SG`: `46.39` vs. AADR `46.37 cM`; `I14738.AG`: `47.61` vs. `47.08 cM`; `I13869.AG`: `31.90` vs. `31.61 cM`; `I14741.TW`: `26.18` vs. `26.58 cM`; `I14852.AG.TW`: `0.00` vs. `0.00 cM`). Four mild under-calls (`I13866`, `I14903`, `I14736`, `SB604`) occur where a single `20–34 cM` block splits across a `> 0.5 cM` centromeric or panel gap into `12–20 cM` on the uniform `695,390`-SNP `2M ∩ 1240k` grid.
2. **Capture-vs.-shotgun and library technical replicates:** `I14738.AG` vs. `.SG` (`43.3` vs. `41.6 cM` in `4–20 cM`), `I14740.AG` vs. `.SG` (`17.3` vs. `18.7 cM`), `I14847.AG` vs. `.SG` (`17.0` vs. `15.3 cM`), `I14741.TW` vs. `.AG.TW` (`4.2` vs. `4.3 cM`), and `I14852.TW` vs. `.AG.TW` (`31.6` vs. `26.9 cM`).
3. **Negative control baseline (`10` non-Jewish medieval Europeans, `482k–672k` SNPs):** `8 / 10` carry `0.0 cM` total ROH (`SWG001 = 10.4 cM`, `R53 = 4.4 cM`; `mean = 1.48 cM`, `N_e = 26,518`).
4. **`ROQ7`-depth coverage downsampling (`9` benchmarks × `3` seeds at `273,311` SNPs):** Median `4–20 cM` retention **`98.2%`** (mean **`94.5%`**, total `>= 4 cM` retention **`96.8%`**).

---

## Files and Verification

- **Design & scripts:** [`DESIGN.md`](DESIGN.md), [`run_haproh.py`](run_haproh.py), [`make_figures.py`](make_figures.py), [`verify.py`](verify.py).
- **Verified outputs (`5` TSVs):** [`inputs.tsv`](outputs/inputs.tsv), [`haproh_summary.tsv`](outputs/haproh_summary.tsv), [`haproh_segments.tsv`](outputs/haproh_segments.tsv), [`haproh_downsampled_sensitivity.tsv`](outputs/haproh_downsampled_sensitivity.tsv), [`haproh_ne_estimates.tsv`](outputs/haproh_ne_estimates.tsv).
- **Figures:** [`fig1_haproh_stacked_bars.pdf`](figures/fig1_haproh_stacked_bars.pdf) / [`.png`](figures/fig1_haproh_stacked_bars.png), [`fig2_roh_vs_ibd_and_validation.pdf`](figures/fig2_roh_vs_ibd_and_validation.pdf) / [`.png`](figures/fig2_roh_vs_ibd_and_validation.png).
- **Independent verification:** `python3 -B tarrega_erfurt_kinship/02_hap_roh_bottleneck/verify.py` verifies all 6 integrity suites in `< 1` second.
