# Study 1: Integrated Paleogenomic Profile of Medieval *Tsarfat* Jewry

This study reconstructs an integrated allele-frequency, diploid haplotype, demographic, and uniparental profile of medieval ***Tsarfat*** (northern-French and Anglo-Norman) Jewry by pooling its three dispersed archaeological proxies—1190 CE Anglo-Norman **`Norwich_1190`** (`SB605.SG`, `SB676.SG`, `SB696.SG`; `PRJEB55223`), 1348 CE **`Tarrega_West`** (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`; `PRJEB107193`), and 14th-century **`Erfurt_I14852`** (`I14852.AG.TW` / `I14852.AG`; `PRJEB53475`)—and evaluates this profile systematically against the remaining three medieval European Jewish spheres: Rhineland ***Ashkenaz*** (`Erfurt_ME_core`, `n = 12`), Slavic-admixed ***Knaan*** (`Erfurt_EU`, `n = 11`), and Catalan ***Sepharad*** (`Tarrega_Iberian`: `ROQ2`, `ROQ3`, `ROQ13`), alongside living Jewish populations (`Behar et al. 2013` `khazar3` Estonian Biocentre release and `272` Gladstein–Hammer Ashkenazi controls).

Zero new sequencing downloads were executed; all stages run on public caches (`AADR v66.p1`, `PRJEB107193`, `PRJEB53475`, `PRJEB55223`, `Behar 2013`, `1000 Genomes Phase 3`, and Study 2–3 diploid/ROH outputs) recorded with SHA-256 digests in [`outputs/inputs.tsv`](outputs/inputs.tsv). Pre-registered hypotheses and identifiability bounds appear in [`DESIGN.md`](DESIGN.md).

---

## Executive Synthesis

1. **Single-Stream *Tsarfat* Homogeneity Across Three Countries (`H1a` supported):** Official `ADMIXTOOLS 8.0.2` `qpWave` (`12` global/West Eurasian outgroups) places all five 14th-century *Tsarfat* individuals (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`, `I14852`) together with transversion-clean 1190 CE `Norwich_1190` into a single deep ancestry stream (`6`-way joint rank `0`: $\chi^2 = 46.55$, $\mathrm{dof} = 55$, `p = 0.784`). Kinship-pruned four-individual subsets (`Tsarfat_4_ROQ` = `{ROQ1, ROQ4, ROQ5, ROQ7}`, `p = 0.632` all / `0.621` TV; `Tsarfat_4_I14852` = `{ROQ1, ROQ4, ROQ5, I14852}`, `p = 0.648` all / `0.957` TV) yield stable, mutually consistent pairwise `qpWave`, `F_ST`, and `qpAdm` estimates. Across the four spheres, `Tsarfat`, `Ashkenaz`, and `Sepharad` form a single deep Western Jewish clade (`Western3_spheres_joint` `p = 0.832` all / `0.624` TV), separating jointly from eastern European–shifted `Knaan` (`All4_spheres_joint` rank `0` `p = 2.77 × 10^-22` all / `p = 0.0122` TV; rank `1` `p = 0.831`).
2. **Cladality-vs.-Bottleneck Dissociation Separating *Tsarfat* from Rhineland *Ashkenaz*:** Deep ancestry cladality between `Tsarfat_4_ROQ` and `Ashkenaz_ErfME` (`qpWave` `p = 0.893` all / `0.989` TV) coexists with substantial allele-frequency divergence (`te32` diploid Hudson $F_{\mathrm{ST}} = 0.00638 \pm 0.00087$, $Z = 7.32$; raw pseudohaploid capture $F_{\mathrm{ST}} = 0.01002 \pm 0.00211$, $Z = 4.76$; `Tsarfat_4_I14852` diploid $0.00683 \pm 0.00080$, raw $0.00661 \pm 0.00181$). Pairwise $F_{\mathrm{ST}}$ places *Tsarfat* geometrically between *Sepharad* (`0.00336–0.00489`) and *Ashkenaz* (`0.00638–0.00683`), summing cleanly to `Ashkenaz` vs. `Sepharad` (`0.01263 \pm 0.00110`). Retaining both [close relatives](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md), ROQ7 and I14852, in `Tsarfat_5` inflates $F_{\mathrm{ST}}$ uniformly by `~+0.003` across every contrast (`0.00951` vs. `Ashkenaz`), illustrating the necessity of kinship pruning.
3. **Rhineland *Ashkenaz* Amplified the Genome-Wide Founder-Drift Signature (`H3a` refined):** Across `2,256` LD-pruned SNPs ascertained strictly outside medieval genomes (`|AF(AJ272_train) - AF(TSI_train + Med)| >= 0.15`, anchored at `AJ272_heldout = 100.0%` and `TSI_heldout = 5.6% ± 0.7%`), `Ashkenaz_ErfME` captures **`111.4% ± 5.7%`** of the modern Ashkenazi shift (`118.2% ± 14.3%` TV), exceeding modern Ashkenazim because living Ashkenazim diluted Rhineland drift through admixture with `Knaan_ErfEU` (`57.2% ± 5.0%`). Medieval *Tsarfat* captures **`45.8% ± 7.5%`** (`Tsarfat_4_ROQ`) to **`48.7% ± 6.8%`** (`Tsarfat_5`; TV `49.0–51.5%`), sitting `+66.1% ± 9.5%` ($Z = 6.95$, TV $Z = 2.93$) below `Ashkenaz_ErfME`, with zero individual-level overlap across all `5` *Tsarfat* burials (`36.3%–65.8%`) and all `12` `Erfurt_ME_core` burials (`83.5%–140.2%`). On an ancestry-matched `AJ272` vs. non-Ashkenazi Mediterranean Jewish (`Italy_Jew + Turkish/Balkan Sephardic`) baseline (`12,337` LD SNPs, removing shared Levantine ancestry), `Sepharad_TarIbe` anchors near zero (`-21.4% ± 15.3%`), `Tsarfat_4_ROQ` rises modestly (`+21.7% ± 16.4%`, `+43.0% ± 21.3%` above `Sepharad`), `Knaan_ErfEU` reaches `54.9% ± 10.4%`, and `Ashkenaz_ErfME` reaches `79.9% ± 10.8%` (`+58.8% ± 20.2%` above `Tsarfat_4_ROQ`, $Z = 2.92$).
4. **Living Jewish Diaspora Legacy (`H2a` refined):** On unimputed raw capture (`155,282` SNPs; Mizrahi controls `Iraq_Jew`, `Iran_Kurd_Jew`, `Yemen_Jew` unbiased at $|Z| \le 1.06$), `Behar 2013` `France_Jew` (`n = 6`, $Z = -4.64$), `Western_Ashkenazi` ($Z = -3.27$), and `Romanian_Jew` ($Z = -2.38$) show excess drift sharing with `Ashkenaz_ErfME` over `Tsarfat_4_ROQ`, and all living `Behar 2013` Ashkenazi/French panels carry `89.2%–106.8%` of the pure `AJ272`-vs.-`MedJew` founder-drift signature—indicating that `Behar 2013`'s modern `FranceJewF` sample derives predominantly from post-bottleneck Ashkenazi/Alsatian lineages. In `qpAdm`, living `France_Jew` models as `100.6% ± 14.7%` `Tsarfat_4_ROQ` (`p = 0.836`) or `93.0% ± 9.4%` `Ashkenaz_ErfME` (`p = 0.373`, near-zero `Knaan`), `Western_Ashkenazi` as `67.6% Tsarfat_4_ROQ + 32.4% Knaan` (`p = 0.061`), `Eastern_Ashkenazi` as `54.9% Ashkenaz + 45.1% Knaan` (`p = 0.742`) or `62.2% Tsarfat_4_ROQ + 37.8% Knaan` (`p = 0.684`), `Balkan_Sephardic` as `97.1% Sepharad_TarIbe` (`p = 0.436`), and `Morocco_Jew` as `95.2% Sepharad_TarIbe + 4.8% ± 1.7% Moroccans` (`p = 0.397`).
5. **Convergent Demographic, Maternal (`mtDNA`), and `chrX` Divergence Between *Tsarfat* and *Ashkenaz* (`H4`):**
   - **Unified `hapROH` `MLE_ROH_Ne` (including `ROQ1`):** Adding `ROQ1` (`3` blocks, `33.42 cM`) produces `Tsarfat_5` `N_e = 2,200` (`95% CI: 1,310–4,108`) and kinship-pruned `Tsarfat_4_ROQ` `N_e = 2,348` (`1,299–4,890`), both with non-overlapping 95% profile-likelihood intervals above `Ashkenaz_ErfME` (`N_e = 951`, `95% CI: 755–1,222`; non-consanguineous `n = 9`: `1,027`, `776–1,392`). Pooling non-consanguineous Norwich (`SB605`, `SB676`) yields `N_e = 1,753` (`1,174–2,784`).
   - **Uniparental Maternal Founder Split:** Canonical Ashkenazi maternal founder `K1a1b1a` appears in **`0 / 9` (`0.0%`)** medieval *Tsarfat* burials (`0/4` unrelated Norwich, `0/4` `Tarrega_West`, `0/1` `I14852`) versus **`7 / 12` (`58.3%`)** `Ashkenaz_ErfME` (two-sided Fisher `p = 0.00712`; `0/8` independent maternal lineages `p = 0.0147`). Expanding to the four canonical Ashkenazi maternal founders (`K1a1b1a`, `K1a9`, `K2a2a1`, `N1b1b1`) widens the split to **`0 / 9` (`0.0%`)** in *Tsarfat* (`8` distinct lineages, $\exp(H) = 7.72$) versus **`9 / 12` (`75.0%`)** in `Ashkenaz_ErfME` ($\exp(H) = 3.86$, two-sided Fisher **`p = 0.00112`**; `0/8` independent lineages **`p = 0.00138`**). The six men in the composite sample carry six distinct paternal lineages.
   - **Non-PAR `chrX` vs. Autosome Diversity & Keinan `Q` (`164,900` non-PAR `chrX` SNPs vs. `286,013` autosomal `1000G RAF`-matched SNPs):** Relative to `1000G` global heterozygosity, *Tsarfat* preserves unbottlenecked `chrX` diversity (`Tsarfat_4_ROQ` $1.020 \pm 0.031$, $Z = +0.64$; `Tsarfat_5` $0.995 \pm 0.022$, $Z = -0.24$), contrasting with significant `chrX` diversity depletion in `Ashkenaz_ErfME` (`0.936 ± 0.021`, $Z = -2.99$; TV `0.930 ± 0.022`, $Z = -3.12$) and excess `chrX` pairwise drift between `Ashkenaz_ErfME` and `Knaan_ErfEU` ($F_{\mathrm{ST},X} = 0.03069$, $F_{\mathrm{ST},A} = 0.01514$, Keinan $Q = 0.485 \pm 0.112$, $Z = -2.37$ below neutral `0.75`; TV $Q = 0.492 \pm 0.118$, $Z = -2.19$).
   - **Chromosomal `272`-AJ IBD Landscape:** Across all `22` autosomes (`>= 6 cM`), `Ashkenaz_ErfME` maintains higher sharing on every chromosome (`0.46–1.04 cM/AJ/Morgan`) than `Tsarfat_4_ROQ` (`0.01–0.19`), `Knaan_ErfEU` (`0.16–0.32`), and `Sepharad_TarIbe` (`0.01–0.11`). Chromosome-wide `22`-point correlation between *Tsarfat* and *Ashkenaz* is slightly negative and nonsignificant (`r = -0.21, p = 0.351` for `Tsarfat_4_ROQ`; `r = -0.22, p = 0.326` for `Tsarfat_5`), weighing against genome-wide parallel chromosome scaling under `n = 4–5` sampling variance; fine-scale `5-cM` window scans identify shared pericentromeric and autosomal founder hotspots peaking in both *Tsarfat* and *Ashkenaz* (`chr1: 145–170 cM`, `chr3: 145–155 cM`, `chr12: 55–60 cM`).

---

## 1. Internal *Tsarfat* Homogeneity, Pairwise $F_{\mathrm{ST}}$, and Modern Diaspora Legacy

![Deep cladality vs bottleneck drift and modern Jewish diaspora 4-sphere f4](figures/fig1_tsarfat_homogeneity_and_modern_legacy.png)

### 1.1 Internal Homogeneity and Four-Sphere Rank (`qpWave`, `12` Outgroups)

Every individual and pooled `qpWave` test in [`outputs/tsarfat_homogeneity_qpwave.tsv`](outputs/tsarfat_homogeneity_qpwave.tsv) uses unimputed raw capture genotypes matched to `Behar 2013` (`155,282` unambiguous SNPs; `27,259` transversions; polarity gate `French` vs. `af_eur` `r = 0.9824`). Multi-individual populations run under `allsnps: YES` with `inbreed: YES`; single-individual tests (`IND_*`) run under `allsnps: NO` to satisfy `ADMIXTOOLS 8.0.2` single-sample variance rules.

| Test (`Left` populations) | SNP Mode | `dof` | $\chi^2$ | Rank-0 `p` | Rank-1 `p` | Interpretation |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `ROQ1, ROQ4, ROQ5, ROQ7, I14852, Norwich_1190` (`6`-way) | TV | 55 | 46.55 | **`0.7843`** | `0.9667` | All 3 *Tsarfat* proxy sites fit 1 ancestry stream |
| `ROQ1, ROQ4, ROQ5, ROQ7` (pruned `4`-way) | All / TV | 33 | 29.70 / 29.92 | **`0.6324` / `0.6213`** | `0.7698` / `0.7977` | Mutually cladal internal Tàrrega *Tsarfat* core |
| `ROQ1, ROQ4, ROQ5, I14852` (pruned `4`-way) | All / TV | 33 | 29.38 / 20.45 | **`0.6483` / `0.9568`** | `0.7919` / `0.9655` | `I14852` indistinguishable from `ROQ1, 4, 5` |
| `ROQ1` vs. `I14852` | All / TV | 11 | 10.06 / 15.25 | `0.5255` / `0.1714` | `1.0000` | `ROQ1` cladal with `I14852` |
| `ROQ1` vs. `Knaan_ErfEU` | All / TV | 11 | 31.27 / 22.89 | **`0.0010` / `0.0183`** | `1.0000` | `ROQ1` cleanly excludes `Knaan_ErfEU` |
| `Tsarfat_4_ROQ` vs. `Norwich_1190` | TV | 11 | 8.99 | **`0.6225`** | `1.0000` | 1348 Tàrrega *Tsarfat* cladal with 1190 Norwich |
| `Tsarfat_4_I14852` vs. `Norwich_1190` | TV | 11 | 8.01 | **`0.7121`** | `1.0000` | Kinship-pruned `I14852` proxy cladal with Norwich |
| `Tsarfat_4_ROQ` vs. `Ashkenaz_ErfME` | All / TV | 11 | 5.69 / 3.13 | **`0.8933` / `0.9888`** | `1.0000` | Deep-ancestry cladal with Rhineland *Ashkenaz* |
| `Western3_spheres_joint` (`Tsarfat`, `Ashkenaz`, `Sepharad`) | All / TV | 22 | 15.66 / 19.34 | **`0.8324` / `0.6244`** | `0.8473` / `0.9794` | All three Western spheres share one deep base |
| `All4_spheres_joint` (`+ Knaan_ErfEU`) | All / TV | 33 | 180.71 / 53.91 | **`2.77 × 10^-22` / `0.0122`** | **`0.8308` / `0.5694`** | `Knaan_ErfEU` introduces the sole second stream |

### 1.2 Pairwise Hudson $F_{\mathrm{ST}}$ (`te32` Diploid vs. Raw Capture)

From [`outputs/tsarfat_af_divergence_fst.tsv`](outputs/tsarfat_af_divergence_fst.tsv) (`5-cM` block jackknife; diploid allele counts for `te32`, haploid counts for raw capture):

| Sphere Contrast | Diploid All $F_{\mathrm{ST}}$ ($\pm$ SE) | Diploid $Z$ | Raw Capture All $F_{\mathrm{ST}}$ ($\pm$ SE) | Diploid TV $F_{\mathrm{ST}}$ ($\pm$ SE) |
| :--- | :---: | :---: | :---: | :---: |
| `Tsarfat_4_I14852` vs. `Sepharad_TarIbe` | `0.00336 ± 0.00137` | `2.46` | `0.00387 ± 0.00248` | `0.00470 ± 0.00222` |
| `Tsarfat_4_ROQ` vs. `Sepharad_TarIbe` | `0.00489 ± 0.00142` | `3.45` | `0.00714 ± 0.00256` | `0.00776 ± 0.00222` |
| `Tsarfat_4_ROQ` vs. `Ashkenaz_ErfME` | **`0.00638 ± 0.00087`** | **`7.32`** | `0.01002 ± 0.00211` | `0.00575 ± 0.00146` |
| `Tsarfat_4_I14852` vs. `Ashkenaz_ErfME` | **`0.00683 ± 0.00080`** | **`8.55`** | `0.00661 ± 0.00181` | `0.00609 ± 0.00142` |
| `Tsarfat_5` (with `ROQ7×I14852` kin) vs. `Ashkenaz_ErfME` | `0.00951 ± 0.00076` | `12.48` | `0.00954 ± 0.00168` | `0.00951 ± 0.00130` |
| `Tsarfat_4_ROQ` vs. `Knaan_ErfEU` | `0.01072 ± 0.00090` | `11.92` | `0.01297 ± 0.00196` | `0.01033 ± 0.00151` |
| `Ashkenaz_ErfME` vs. `Sepharad_TarIbe` | **`0.01263 ± 0.00110`** | **`11.52`** | `0.01557 ± 0.00198` | `0.01360 ± 0.00170` |
| `Knaan_ErfEU` vs. `Sepharad_TarIbe` | `0.01207 ± 0.00106` | `11.39` | `0.01443 ± 0.00183` | `0.01192 ± 0.00160` |
| `Ashkenaz_ErfME` vs. `Knaan_ErfEU` | **`0.01428 ± 0.00050`** | **`28.39`** | `0.01421 ± 0.00109` | `0.01416 ± 0.00081` |

Shotgun `Norwich_1190` (`AADR` `.SG`, `n = 3` pseudohaploid TV) shows a uniform `~0.055` capture-vs.-shotgun plus small-well baseline offset across all pairwise $F_{\mathrm{ST}}$ rows (`0.0595 ± 0.0059` vs. `Tsarfat_5` < `0.0596` vs. `Tsarfat_4_I14852` < `0.0628` vs. `Tsarfat_4_ROQ` < `0.0653` vs. `Ashkenaz_ErfME` < `0.0702` vs. `Knaan_ErfEU` < `0.0750` vs. `Sepharad_TarIbe`), preserving exact monotonic proximity to *Tsarfat* alongside a technology offset that `qpWave` cancels cleanly (`p = 0.623–0.784`).

### 1.3 Living Jewish Diaspora 4-Sphere $f_4$ and `qpAdm` (`Behar 2013`)

Comparing `raw_capture` against `te32_diploid` in [`outputs/modern_jewish_4sphere_f4.tsv`](outputs/modern_jewish_4sphere_f4.tsv) exposes a subtle `1000G Phase 3` reference-shrinkage artifact on imputed `f4`: lower-coverage `Tarrega_West` imputed genotypes shift uniformly by `-0.00075` toward `Yoruba` relative to higher-coverage `Ashkenaz_ErfME`, pulling even `Iraq_Jew` (`Z = -3.64`) and `Yemen_Jew` (`Z = -4.18`) artificially negative on `te32_diploid`. Unimputed `raw_capture` avoids this reference-shrinkage shift (`Iraq_Jew Z = +0.80`, `Iran_Kurd_Jew Z = +0.84`, `Yemen_Jew Z = +1.06`) and anchors all primary $f_4$ and `qpAdm` inferences ([`outputs/modern_jewish_4sphere_qpadm.tsv`](outputs/modern_jewish_4sphere_qpadm.tsv)):

| Modern Target (`Behar 2013`) | Raw $f_4$ (`Ashk` over `Tsar`) $Z$ | Raw $f_4$ (`Ashk` over `Seph`) $Z$ | Raw $f_4$ (`Tsar` over `Seph`) $Z$ | Top Parsimonious 2-Way `qpAdm` Fit (All SNPs, `dof = 10`) | `qpAdm` `p` |
| :--- | :---: | :---: | :---: | :--- | :---: |
| `France_Jew` (`n = 6`) | **`+4.64`** | **`+6.32`** | `+1.84` | `100.6% Tsarfat_4_ROQ − 0.6% Knaan` (`SE 14.7%`) / `93.0% Ashkenaz + 7.0% Knaan` (`SE 9.4%`) | `0.836` / `0.373` |
| `Western_Ashkenazi` (`n = 9`) | **`+3.27`** | **`+5.03`** | `+1.50` | `67.6% Tsarfat_4_ROQ + 32.4% Knaan` (`SE 15.7%`) | `0.061` |
| `Eastern_Ashkenazi` (`n = 9`) | `+1.83` | **`+4.31`** | `+2.11` | `54.9% Ashkenaz + 45.1% Knaan` (`SE 6.2%`) / `62.2% Tsarfat_4_ROQ + 37.8% Knaan` (`SE 10.8%`) | `0.742` / `0.684` |
| `Romanian_Jew` (`n = 3`) | `+2.38` | `+3.08` | `+0.71` | *(Small `n = 3`; excluded from `qpAdm`)* | — |
| `Italy_Jew` (`n = 10`) | `+0.29` | `+2.18` | `+1.67` | `100.9% Sepharad − 0.9% Knaan` (`SE 10.3%`) | `0.567` |
| `Turkish_Sephardic` (`n = 10`) | `-1.03` | `+0.28` | `+1.07` | `101.2% Sepharad − 1.2% Moroccans` (`SE 1.8%`) | `0.172` |
| `Balkan_Sephardic` (`n = 9`) | `+0.34` | `+1.03` | `+0.54` | `97.1% Sepharad + 2.9% Knaan` (`SE 10.3%`) | `0.436` |
| `Morocco_Jew` (`n = 15`) | `-1.27` | `-0.41` | `+0.76` | **`95.2% Sepharad_TarIbe + 4.8% Moroccans`** (`SE 1.7%`; TV `94.1%/5.9%`, `p = 0.522`) | **`0.397`** |
| `Iraq` / `Iran_Kurd` / `Yemen_Jew` | `-0.80` to `-1.06` | `-0.11` to `+0.49` | `+0.78` to `+1.13` | Negative controls (flat zero bias on raw capture) | — |

Because `Tsarfat`, `Ashkenaz`, and `Sepharad` are deep-ancestry cladal (`Western3_spheres_joint` `p = 0.832`), pairwise `qpAdm` models combining two Western spheres (`Tsarfat + Sepharad` or `Tsarfat + Ashkenaz`) yield collinear weights (`SE = 36–40`) and lack mixture identifiability. Separating these three Western spheres relies on drift-sensitive $f_4$, $F_{\mathrm{ST}}$, founder-drift enrichment, diploid IBD, `hapROH`, and uniparental markers. On proximal `khazar3` Eurasian sources ([`outputs/tsarfat_qpadm_proximal.tsv`](outputs/tsarfat_qpadm_proximal.tsv)), transversion-clean `Norwich_1190` fits `53.3% Lebanese + 37.9% French + 8.8% Moroccan` (`p = 0.153`), and `4`-way models return zero Slavic (`Belorussian`) ancestry in `Tsarfat_4_ROQ` (`-0.3% ± 4.3%`), `Ashkenaz_ErfME` (`-6.1% ± 3.3%`), and `Sepharad_TarIbe` (`-4.8% ± 4.4%`), contrasting with `+23.0% ± 3.2%` in `Knaan_ErfEU`.

---

## 2. Genome-Wide Ashkenazi Founder-Drift Capture and Functional Variant Audit

![Genome-wide Ashkenazi founder-drift capture and high-confidence functional alleles](figures/fig2_founder_drift_and_functional_profile.png)

### 2.1 Unbiased Founder-Drift Enrichment (`TSI+Med` and Pure `MedJew` Baselines)

To quantify how much of the modern Ashkenazi allele-frequency bottleneck was already present in each medieval sphere without circularity, we split `AJ272` (`136` train / `136` held-out) and evaluated two independent ascertainment baselines ([`outputs/founder_drift_enrichment.tsv`](outputs/founder_drift_enrichment.tsv), [`outputs/founder_drift_pure_aj_vs_medjew.tsv`](outputs/founder_drift_pure_aj_vs_medjew.tsv), [`outputs/founder_drift_per_individual.tsv`](outputs/founder_drift_per_individual.tsv)):

1. **Non-Jewish Mediterranean baseline (`TSI_train + af_med`, `2,256` LD SNPs at $|\Delta| \ge 0.15$; `348` TV):** Captures both shared Jewish-vs.-Tuscan Levantine ancestry (`~41%`, visible in `Sepharad_TarIbe`) and post-split Ashkenazi founder drift (`+66–72%` excess in `Ashkenaz_ErfME`).
2. **Ancestry-matched non-Ashkenazi Mediterranean Jewish baseline (`Behar 2013` `Italy_Jew + Turkish_Sephardic + Balkan_Sephardic`, `15` train / `14` held-out, `12,337` LD SNPs at $|\Delta| \ge 0.12$; `2,083` TV):** Subtracts shared Levantine/Southern-Mediterranean Jewish ancestry completely, anchoring `Sepharad_TarIbe` near `0%` (`-21.4% ± 15.3%`) and isolating pure post-split Ashkenazi founder drift (with wider SEs reflecting `n = 14` held-out denominator size).

| Cohort / Contrast | `TSI+Med` All (`2,256` SNPs) | `TSI+Med` TV (`348` SNPs) | Pure `MedJew` All (`12,337` SNPs) | Individual Range (`TSI+Med` All) |
| :--- | :---: | :---: | :---: | :---: |
| `AJ272_heldout` (`n = 136`, anchor) | `100.0%` | `100.0%` | `100.0%` | — |
| `Behar_France_Jew` / `Eastern_AJ` / `Western_AJ` | — | — | `106.8%` / `95.3%` / `89.2%` | — |
| **`Ashkenaz_ErfME`** (`n = 12`) | **`111.4% ± 5.7%`** | **`118.2% ± 14.3%`** | **`79.9% ± 10.8%`** | **`83.5% – 140.2%`** (`12/12 > 83%`) |
| `Norwich_1190` (`n = 3`, TV only) | — | `75.2% ± 20.1%` | `8.6% ± 39.0%` *(TV)* | `55.5% – 106.4%` *(TV)* |
| `Knaan_ErfEU` (`n = 11`) | `57.2% ± 5.0%` | `58.3% ± 12.5%` | `54.9% ± 10.4%` | `38.7% – 81.8%` |
| **`Tsarfat_5`** (`ROQ1, 4, 5, 7, I14852`) | **`48.7% ± 6.8%`** | **`51.5% ± 16.3%`** | `3.9% ± 14.4%` | **`36.3% – 65.8%`** (`5/5 < 66%`) |
| **`Tsarfat_4_ROQ`** (pruned `ROQ1, 4, 5, 7`) | **`45.8% ± 7.5%`** | **`49.0% ± 18.0%`** | **`21.7% ± 16.4%`** | `36.3% – 65.8%` |
| `Tsarfat_4_I14852` (pruned `ROQ1, 4, 5, I14852`) | `47.5% ± 7.2%` | `54.8% ± 16.8%` | `6.8% ± 15.0%` | `36.3% – 65.8%` |
| `Sepharad_TarIbe` (`ROQ2, 3, 13`) | `40.8% ± 7.3%` | `61.0% ± 17.5%` | `-21.4% ± 15.3%` | `28.3% – 49.8%` |
| `TSI_heldout_ctrl` / `CEU_ctrl` | `5.6% ± 0.7%` / `5.4% ± 1.5%` | `6.0% ± 1.5%` / `8.6% ± 3.6%` | `0.0%` (`MedJew_heldout`) | — |
| **DIFF: `Ashkenaz_ErfME − Tsarfat_4_ROQ`** | **`+66.1% ± 9.5%` ($Z = 6.95$)** | **`+67.5% ± 23.0%` ($Z = 2.93$)** | **`+58.8% ± 20.2%` ($Z = 2.92$)** | Zero overlap (`min 83.5%` vs `max 65.8%`) |
| **DIFF: `Ashkenaz_ErfME − Tsarfat_5`** | **`+63.4% ± 9.0%` ($Z = 7.06$)** | **`+68.1% ± 21.5%` ($Z = 3.17$)** | **`+79.0% ± 18.4%` ($Z = 4.29$)** | — |
| **DIFF: `Tsarfat_4_ROQ − Sepharad_TarIbe`** | `+6.3% ± 10.7%` ($Z = 0.59$) | `-12.2% ± 25.0%` | `+43.0% ± 21.3%` ($Z = 2.01$) | `ROQ7` (`65.8%`) & `I14852` (`65.8%`) lead *Tsarfat* |

Both baselines establish the same demographic geometry: Rhineland `Ashkenaz_ErfME` underwent intense local bottleneck amplification (`111.4%` vs. `TSI`, `79.9%` pure `MedJew`), and medieval *Tsarfat* remained substantially closer to the unbottlenecked Western Jewish baseline (`45.8%–48.7%` vs. `TSI`, `21.7%` pure `MedJew` in `Tsarfat_4_ROQ`). Notably, `ROQ7` (`65.84%`) and `I14852` (`65.80%`) match to `0.04%` at the upper edge of *Tsarfat*, still `17.7%` below the lowest individual in `Ashkenaz_ErfME` (`I13867`, `83.52%`).

### 2.2 Targeted Functional, Pigmentation, Lactase, Plague, and Founder Variant Audit

Auditing all `69` Ashkenazi founder/functional variants from Waldman et al. (2022) `Data S2 Table 6` plus `10` pigmentation/lactase/metabolic markers against `te32` (`1000G Phase 3`) and `AADR v66.p1` ([`outputs/functional_and_founder_variants.tsv`](outputs/functional_and_founder_variants.tsv)) enforces a strict imputation gate: `61 / 79` rare Ashkenazi-private Mendelian mutations (`INFO < 0.40` or absent in `1000G Phase 3`) are excluded from imputation claims, leaving `13` high-confidence imputed variants (`INFO >= 0.40`) and `5` direct `AADR` capture sites:

- **Lactase persistence (`MCM6/LCT rs4988235`, `INFO = 0.949`, `I14852` replicate $\Delta\mathrm{DS} = 0.061$):** Heterozygous carriers `ROQ4` (`DS = 1.00`) and `I14852` (`DS = 1.00`) give `Tsarfat_5 AF = 0.200` (`Ashkenaz_ErfME = 0.136`, `Knaan = 0.091`, `Sepharad = 0.000`), consistent with northern-French/European gene flow into *Tsarfat*.
- **Pigmentation (`SLC45A2 rs16891982` `INFO = 0.833`; `HERC2 rs12913832` `INFO = 0.844`; `TYR rs1042602` `INFO = 0.848`; `SLC24A5 rs1426654` direct `3/3` in *Tsarfat* & `2/2` in Norwich):** `Tsarfat_5` carries `HERC2` blue-eye allele at `AF = 0.374` (`ROQ7 DS = 1.83`, likely homozygous derived; `ROQ1 DS = 1.18`, `ROQ5 DS = 0.72`), matching `Ashkenaz_ErfME` (`0.351`), `Knaan` (`0.392`), and `Sepharad` (`0.334`). `MC1R D294H` (`rs1805009`, `INFO = 0.734`) appears solely in `ROQ7` (`DS = 0.75`).
- **Plague-associated immunity loci (`FCN2 rs17514136`, `INFO = 0.942`; `NLRP14 rs10839708`, `INFO = 0.984`):** `FCN2` (`ROQ5`, `I14852`; `I14852` replicate $\Delta\mathrm{DS} = 0.000$) reaches `0.197` in `Tsarfat_5` and `0.169` in `Ashkenaz_ErfME` (`0.388` in `Knaan`, `0.002` in `Sepharad`); `NLRP14` (`ROQ1`, `ROQ7`, `I14852`; $\Delta\mathrm{DS} = 0.014$) reaches `0.300` in `Tsarfat_5` vs. `0.498` in `Ashkenaz_ErfME` and `0.828` in `Sepharad`.
- **Imputable Mendelian founder loci (`LRRK2 G2019S rs34637584`, `INFO = 0.790`; `GBA N409S rs76763715`, `INFO = 0.431`):** `LRRK2 G2019S` is absent across `Tsarfat_5` (`AF = 0.000`, `0/4` direct AADR) and `Norwich_1190` (`0/2`), appearing in `Ashkenaz_ErfME` (`AF = 0.040`). Published shotgun calls in 1190 CE Norwich (`Brace et al. 2022`) independently document pre-1190 Ashkenazi founder variants (`APC I1307K` in `SB676`, `SEMA3A` in `SB605`).
- **Replicate QC catch (`APOE rs429358`, `INFO = 0.784`):** Eleven of thirteen high-confidence imputed variants replicate tightly between `I14852.AG.TW` and lower-coverage `I14852.AG` ($\Delta\mathrm{DS} \le 0.140$). `APOE rs429358` shows $\Delta\mathrm{DS} = 0.878$ (`I14852.AG.TW` `DS = 1.07` vs. `I14852.AG` `DS = 0.19`; zero direct `AADR` calls), flagging `I14852`'s imputed $\varepsilon4$ dosage as uncertain (`ROQ5` `DS = 0.98` remains well supported).

---

## 3. Chromosomal IBD Landscape, `chrX`/Autosome Balance, Unified `hapROH` $N_e$, and Uniparental Repertoire

![Chromosomal 272-AJ IBD landscape, unified hapROH Ne, and 4-sphere uniparental divergence](figures/fig3_ibd_landscape_chrx_roh_uniparental.png)

### 3.1 Chromosome-by-Chromosome `272`-Ashkenazi IBD Landscape (`chr1–22`)

Exact 2-state diploid Cotterman HMM scoring of all `31` primary `te32` genomes against `272` living Ashkenazi controls (`126,842 / 134,042` aligned LD SNPs; Erfurt vs. `272`-AJ allele-frequency gate `r = 0.9733`; [`outputs/chr_ibd_landscape.tsv`](outputs/chr_ibd_landscape.tsv), [`outputs/chr_ibd_correlations.tsv`](outputs/chr_ibd_correlations.tsv), [`outputs/ibd_window_hotspots.tsv`](outputs/ibd_window_hotspots.tsv)) shows:

- **Uniform hierarchy across all `22` autosomes:** `Ashkenaz_ErfME` leads every single chromosome (`0.46–1.04 cM/AJ/Morgan` at `>= 6 cM`, peaking at `chr6` `1.04` and `chr4` `0.97`), followed by `Knaan_ErfEU` (`0.16–0.32`), `Tsarfat_4_ROQ` (`0.01–0.19`, peaking at `chr17` `0.19`, `chr20` `0.18`, `chr8` `0.17`, `chr11` `0.17`, `chr1` `0.16`), and `Sepharad_TarIbe` (`0.01–0.11`).
- **Absence of genome-wide chromosome-level correlation (`H4a` partial rejection):** Across `22` chromosomes, mean IBD density shows a nonsignificant negative correlation between `Tsarfat_4_ROQ` and `Ashkenaz_ErfME` (`r = -0.21, p = 0.351` at `>= 6 cM`; `r = -0.41, p = 0.056` at `>= 8 cM`), reflecting stochastic founder-haplotype sampling in `n = 4–5` medieval skeletons.
- **Shared fine-scale `5-cM` founder windows (`>= 8 cM`):** Sliding-window scans locate specific shared founder peaks co-enriched in both *Tsarfat* and *Ashkenaz* relative to `Sepharad_TarIbe`: `chr1: 145–170 cM` (`117–157 Mb`: `Tsarfat_4_ROQ 0.83%–0.92%`, `Ashkenaz_ErfME 0.80%–1.47%`, `Sepharad 0.12%–0.25%`), `chr3: 145–155 cM` (`Tsarfat_5 0.59%`, `Ashkenaz_ErfME 0.67%`), and `chr12: 55–60 cM` (`Tsarfat_4_ROQ 0.55%`, `Ashkenaz_ErfME 0.74%`, `Sepharad 0.00%`).

### 3.2 Non-PAR `chrX` vs. Autosome Diversity & Drift Audit (`1000G RAF`-Matched)

Streaming identically ascertained `1000G Phase 3` common variants (`INFO >= 0.70`, `1000G RAF in [0.05, 0.95]`, `GP >= 0.90`, accounting explicitly for male hemizygosity vs. female diploidy across `164,900` non-PAR `chrX` SNPs and `286,013` autosomal SNPs; [`outputs/chrx_vs_autosome_audit.tsv`](outputs/chrx_vs_autosome_audit.tsv)):

| Sphere / Pair | `chrX` Alleles (`M/F`) | All SNPs `H_X` / `H_A` or $F_{\mathrm{ST},X}$ / $F_{\mathrm{ST},A}$ | Rel. Retention `(H_X/H_X0)/(H_A/H_A0)` or Keinan $Q$ ($\pm$ SE) | $Z$ vs. Neutral (`1.00` or `0.75`) | TV Replication |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`Tsarfat_4_ROQ`** (diversity) | `5` (`3M/1F`) | `0.3251` / `0.3010` | **`1.0201 ± 0.0311`** | `+0.64` | `1.0157 ± 0.0318` (`Z = +0.49`) |
| **`Tsarfat_5`** (diversity) | `7` (`3M/2F`) | `0.3175` / `0.3022` | **`0.9947 ± 0.0222`** | `-0.24` | `0.9894 ± 0.0232` (`Z = -0.46`) |
| `Knaan_ErfEU` (diversity) | `16` (`6M/5F`) | `0.3168` / `0.3084` | `0.9731 ± 0.0158` | `-1.70` | `0.9713 ± 0.0165` (`Z = -1.74`) |
| **`Ashkenaz_ErfME`** (diversity) | `21` (`3M/9F`) | `0.2974` / `0.3009` | **`0.9363 ± 0.0213`** | **`-2.99`** | **`0.9304 ± 0.0223` (`Z = -3.12`)** |
| `Sepharad_TarIbe` (diversity)* | `5` (`1M/2F`) | `0.2925` / `0.3102` | `0.8924 ± 0.0341` | `-3.16` | `0.8858 ± 0.0354` (`Z = -3.23`) |
| **`Ashkenaz_ErfME` vs. `Knaan_ErfEU`** ($Q$) | `21` vs. `16` | `0.03069` / `0.01514` | **`Q = 0.4853 ± 0.1117`** | **`-2.37`** | **`Q = 0.4917 ± 0.1179` (`Z = -2.19`)** |
| `Ashkenaz_ErfME` vs. `Sepharad_TarIbe` ($Q$) | `21` vs. `5` | `0.02442` / `0.01375` | `Q = 0.5568 ± 0.1998` | `-0.97` | `Q = 0.5159 ± 0.1868` (`Z = -1.25`) |

*\*Note: `Sepharad_TarIbe` carries only `5` `chrX` alleles including 3rd/4th-degree relatives `ROQ2 × ROQ13`. Pairwise `chrX` $F_{\mathrm{ST}}$ involving `Tsarfat` (`5–7` `chrX` alleles, $\mathrm{SE} \approx 0.006$) sits near zero (`-0.006` to `+0.004`), reflecting limited pairwise `chrX` power at `n <= 7` alleles.*

### 3.3 Unified Medieval *Tsarfat* `hapROH` `MLE_ROH_Ne` (Including `ROQ1`)

Using official `hapROH` `MLE_ROH_Ne` (`4–20 cM` primary background window; [`outputs/tsarfat_haproh_ne.tsv`](outputs/tsarfat_haproh_ne.tsv)):

| Cohort | $n$ | `4–20 cM` Blocks | Mean Sum `4–20 cM` | Diploid $N_e$ MLE (`95% Profile CI`) |
| :--- | :---: | :---: | :---: | :---: |
| **`Tsarfat_5_incl_ROQ1`** (`ROQ1, 4, 5, 7, I14852`) | `5` | `12` | `20.79 cM` | **`2,200` (`1,310 – 4,108`)** |
| **`Tsarfat_4_ROQ_unrel`** (`ROQ1, 4, 5, 7`) | `4` | `9` | `19.27 cM` | **`2,348` (`1,299 – 4,890`)** |
| `Tsarfat_4_I14852_unrel` (`ROQ1, 4, 5, I14852`) | `4` | `10` | `22.96 cM` | `2,104` (`1,198 – 4,209`) |
| `Tsarfat_plus_Norwich_nonconsang` (`+ SB605, SB676`) | `7` | `21` | `25.57 cM` | `1,753` (`1,174 – 2,784`) |
| `Norwich_nonconsang_2` (`SB605, SB676`) | `2` | `9` | `37.54 cM` | `1,164` (`642 – 2,435`) |
| **`Ashkenaz_ErfME_all12`** (`Erfurt_ME_core`) | `12` | `66` | `42.32 cM` | **`951` (`755 – 1,222`)** |
| `Ashkenaz_ErfME_nonconsang9` | `9` | `46` | `39.44 cM` | `1,027` (`776 – 1,392`) |
| `Knaan_ErfEU_unrel9` / `all11` | `9` / `11` | `39` / `40` | `33.03` / `27.39 cM` | `1,212` (`898 – 1,691`) / `1,443` (`1,074 – 2,004`) |
| `Sepharad_TarIbe_3` (`ROQ2, 3, 13`) | `3` | `8` | `21.01 cM` | `1,972` (`1,056 – 4,330`) |
| `Medieval_Europe_Control_10` | `10` | `2` | `1.48 cM` | `26,518` (`8,591 – 159,137`) |

### 3.4 Complete Four-Sphere Uniparental (`mtDNA` and `chrY`) Repertoire

Full lineage assignments and exact Fisher tests appear in [`outputs/uniparental_4sphere_repertoire.tsv`](outputs/uniparental_4sphere_repertoire.tsv) and [`outputs/uniparental_tests.tsv`](outputs/uniparental_tests.tsv):

| Sphere | $n$ (Indep. Mat.) | Distinct `mtDNA` | Effective $\exp(H)$ | `K1a1b1a` | AJ Big-4 (`K1a1b1a, K1a9, K2a2a1, N1b1b1`) | Male `chrY` Macro-Lineages ($n_{\mathrm{M}}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| ***Tsarfat*** (`Norwich + Tarrega_West + I14852`) | `9` (`8`) | **`8`** | **`7.72`** (`8.00`) | **`0 / 9` (`0.0%`)** | **`0 / 9` (`0.0%`)** | E1b1b, E2, G1a, J1, J2a and T1a (`6` males) |
| ***Ashkenaz*** (`Erfurt_ME_core`) | `12` (`12`) | `6` | **`3.86`** | **`7 / 12` (`58.3%`)** | **`9 / 12` (`75.0%`)** | `J2a` (2), `R1b-Z2103` (1) (`3` males) |
| ***Knaan*** (`Erfurt_EU`) | `11` (`10`) | `9` | `8.55` (`8.71`) | `2 / 10` (`20.0%`) | `2 / 10` (`20.0%`) | `R1b-Z2103` (2), `R1b-L51` (1), `E1b1b` (1), `J1` (1), `T1a` (1) (`6` males) |
| ***Sepharad*** (`Tarrega_Iberian` high-cov / all) | `3` / `6` | `3` / `5` | `3.00` / `4.76` | `0 / 3` / `1 / 6` | `0 / 3` / `1 / 6` | E1b1b (1 male) |

The paternal labels for Tàrrega follow [Pallarés-Viña et al., Table 3](https://www.mdpi.com/2073-4425/17/3/358). ROQ1 carries J-Y31564, ROQ2 E-CTS9507 and ROQ4 G-PH1944. The published E-Y231455 assignment for ROQ7 lies within the broader E2 lineage supported by the read audit.

Exact two-sided Fisher tests contrasting *Tsarfat* against Rhineland *Ashkenaz* (`Erfurt_ME_core`):
- **`mtDNA K1a1b1a`:** `0/9` vs. `7/12` -> **`p = 0.00712`** (`0/8` independent maternal lineages: `p = 0.01465`; 14th-century *Tsarfat* `0/5`: `p = 0.04412`).
- **Canonical Ashkenazi Big-4 `mtDNA` (`K1a1b1a`, `K1a9`, `K2a2a1`, `N1b1b1`):** `0/9` vs. `9/12` -> **`p = 0.00112`** (`0/8` independent maternal lineages: **`p = 0.00138`**; 14th-century *Tsarfat* `0/5`: **`p = 0.00905`**).

Combined with `H_X/H_A` preservation in *Tsarfat* (`0.995–1.020`) versus `chrX` depletion in `Ashkenaz_ErfME` (`0.936`, $Z = -2.99$) and wider autosomal `hapROH` $N_e$ (`2,200–2,348` vs. `951`), these data favor a **two-stage demographic formation of Western European Jewry**: a shared, wider-$N_e$ Western Jewish continuum spanning northern France, Anglo-Norman England, and western Germany (carrying deep Levantine–Mediterranean ancestry and early shared founder haplotypes including `H5c2`, `chr1:145–170 cM`, and Norwich `APC I1307K`), followed by an intense, maternally narrowed secondary bottleneck inside Rhineland *Ashkenaz* (`Erfurt_ME_core`) that amplified `K1a1b1a`/`K1a9`/`N1b1b1` to `75%`, depressed `chrX` diversity, and pushed genome-wide Ashkenazi founder-drift alleles past `100%` of modern Ashkenazi frequencies prior to later admixture with Slavic-bearing `Knaan` (`Erfurt_EU`).

**Subsequent test of this interpretation.** The [demographic comparison in Study 3](../03_demographic_separation/README.md) found a persistent excess of shared segments within the Erfurt core. On the expanded set of 119,857 transversions, the allele-frequency estimate for the primary comparison fell short of the registered threshold. Several histories of separation and contact fit the segment lengths. The two-stage sequence proposed here remains a hypothesis.

---

## Reproducibility and Tracked Artifacts

- **Scripts:**
  - [`stage1_tsarfat_homogeneity_and_modern_modeling.py`](stage1_tsarfat_homogeneity_and_modern_modeling.py) — Hudson $F_{\mathrm{ST}}$, `Behar 2013` 4-sphere $f_4$, and `ADMIXTOOLS 8.0.2` `qpWave`/`qpAdm`.
  - [`stage2_founder_drift_and_functional_audit.py`](stage2_founder_drift_and_functional_audit.py) — Split-half unbiased Ashkenazi founder-drift capture (`TSI+Med` and `MedJew` baselines) and `INFO >= 0.40` / direct `AADR` functional variant audit.
  - [`stage3_ibd_landscape_chrx_roh_uniparental.py`](stage3_ibd_landscape_chrx_roh_uniparental.py) — `chr1–22` `272`-AJ Cotterman IBD landscape, `1000G RAF`-matched non-PAR `chrX`/autosome audit, official `hapROH` `MLE_ROH_Ne`, uniparental repertoire & Fisher tests, and SHA-256 manifest.
  - [`make_figures.py`](make_figures.py) — Generates all three vector PDF + 300-DPI PNG figures in [`figures/`](figures/).
  - [`verify.py`](verify.py) — Standalone verification suite (`6` checks: outputs/figures, SHA-256 manifest, Stage 1–3 numerical gates & independent Fisher recomputation, public-data boundary, and prose calibration).
- **Compact Results:** All `17` TSV tables reside in [`outputs/`](outputs/), anchored by [`outputs/inputs.tsv`](outputs/inputs.tsv).
