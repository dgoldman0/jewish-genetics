# Pre-Registered Design: Benchmarking `atlas-catalog-v2` `short_ld` Templates Against Single-SNP Frequencies and LOCO PCA Across East Eurasian and Afro-Mediterranean Diaspora Loci (`short_ld_atlas_benchmark`)

**Repository:** `jewish-genetics` (`short_ld_atlas_benchmark/`)  
**Status:** Pre-registered before scoring (blind marker, cohort, and split-role coverage audits completed; zero regional affinity or benchmark scores computed)  
**Scope:** Strictly public datasets and read-only upstream pins (`genetic-networks` `14,478`-row Tàrrega-inclusive bundle `8baa81f0...`, `genetic-pattern-atlas` `atlas-catalog-v2` `5763ba50...`, `AADR v66.p1`, `GH_272`, `1000G CEU/TSI`, `Bray_467`, `Behar/khazar3`). Read-only review benchmark; does not alter frozen Study 10 (`10_afro_med_ancient_origins`), Study 11 (`11_east_eurasian_affinities`), `genetic-networks`, or `genetic-pattern-atlas`.

---

## 1. Scientific Question and Motivation

The [Genetic Pattern Atlas](../genetic-pattern-atlas/SCOPE.md) (`atlas-catalog-v2`) builds a precomputed library of `13,801` unsupervised `0.5 cM` multi-marker `short_ld` transversion haplotype templates (`K = 1..4` per window across `3,660` autosomal windows, fitted on `8,273` non-IBD `catalog` ancient individuals relative to `2,069` `reference` individuals). Previous work tested the upgraded toolkit (`phase_review 0.2.6`, `fit_multicopy_cluster`, `MarkerAxis`) primarily on person-centered kinship and phasing questions. Here we test the pattern atlas directly on two genuinely **pattern-centered** diaspora problems operating below standard `>= 8–12 cM` pairwise IBD scales (`0.5–6 cM`):

1. **East Eurasian Ashkenazi windows (Study 11, `44` recurrent `6-cM` windows):** Covered by `320` `0.5 cM` `short_ld` windows (`1,216` templates, `6,519` `1240K` transversions; `2,000` typed in `GH_272`, `851` reserve `GH_272`, `844` in `Bray_467`). Regional origin among ancient Baikal, Mongolia (`Mongolia_East` / `Mongolia_West`), and Northern China (Shandong) is confounded by East–West steppe admixture and sparse markers.
2. **Afro-Mediterranean Ashkenazi pockets (Study 10, `20` `4-Mb` pockets `P01–P20`):** Covered by `135` `0.5 cM` `short_ld` windows (`509` templates, `2,913` `1240K` transversions; `917` typed in `GH_272`, `665` in `Behar/khazar3`, plus `20` native Jewish `ibd_clade` cores in `atlas-catalog-v2`). Provides verified ground-truth ancient founder haplotypes across `19/20` Study 10 ancient anchors present in the `14,478`-row bundle (`P02`, `P04`, `P07`, `P08`, `P14`, `P18` medieval Jewish carriers plus ancient Tunisia, Punic, Roman, and Nubian anchors).

**Central hypothesis to test:** Do prebuilt `0.5 cM` `short_ld` haplotype templates in `atlas-catalog-v2` separate ancient regional origins and match diaspora carriers to ancient sources **better than single-SNP allele frequencies on the exact same markers plus exact Leave-One-Chromosome-Out (LOCO) `PC1..PC10`**, and does any gain come from **true multi-marker haplotype LD** rather than marginal allele-frequency projection or shrinkage?

**Secondary architectural test:** Because `~65–70%` of `atlas-catalog-v2`'s `8,273` `catalog` genomes are West Eurasian while East Asian/Siberian/American (`~20%`) and African/North African (`~2.2%`) cohorts are smaller minorities, we also test whether fitting `short_ld` templates directly on regional ancient `catalog` pools (`RegionalFit_ShortLD`) outperforms the frozen global catalog (`AtlasV2_ShortLD`).

---

## 2. Five Apples-to-Apples Models (Exact Same `short_ld` Transversion Markers)

Every local comparison uses the exact `e_cols` transversion positions stored on each overlapping `atlas-catalog-v2` `short_ld` block:

| Model ID | Description | What it uses |
|---|---|---|
| **`M0` (`LOCO_PCA`)** | Exact Leave-One-Chromosome-Out `PC1..PC10` (`adaptive_kinship.baselines.fit_loco_pca_suite` on the `2,069` `reference` individuals; ridge-projected `lam = 0.01` onto all active ancient genomes) | Genome-wide ancestry from the other 21 autosomes only (zero local markers) |
| **`M1` (`SingleSNP`)** | Independent-marker allele counts / frequencies on the exact `short_ld` transversion columns, evaluated both raw and residualized against `M0` (`LOCO_PCA`) and Study 11's two-axis (`p_EAS - p_AJ`, `p_EUR - p_AJ`) basis | Marginal single-SNP allele frequencies (zero multi-marker LD) |
| **`M2` (`AtlasV2_ShortLD`)** | Prebuilt frozen `atlas-catalog-v2` `0.5 cM` `short_ld` templates (`seq`, `p_ref`, prior derived from `eff_mass_fit`). Pseudo-haploid ancients scored via `pattern_atlas.models.short_ld.project_templates`; diploid moderns scored via exact 1-copy diploid likelihood $P_k(g \mid \tilde{h}_k, \tilde{p}_{\mathrm{bg}})$ vs. background $P_0(g \mid \tilde{p}_{\mathrm{bg}})$ (`e = 0.005`), retaining all heterozygotes (`g = 1`) | Prebuilt global multi-marker `0.5 cM` haplotype templates (zero refitting) |
| **`M2-SHUFFLE` (`LD_Ablation`)** | Exact same `AtlasV2_ShortLD` scoring applied after independently permuting individual rows at each marker column within each regional/carrier stratum (preserving exact per-SNP marginal allele frequencies and missingness while destroying within-window multi-marker LD) | Isolates pure multi-marker LD lift (`M2 - M2_SHUFFLE`) from marginal AF projection |
| **`M3` (`RegionalFit_ShortLD`)** | `pattern_atlas.models.short_ld.fit_local_templates(..., init_method="svd")` refitted strictly on regional `catalog` ancient genomes (`East_Eurasian_catalog` for Study 11's `320` windows; `African_Med_catalog` for Study 10's `135` windows), leaving `reference` and `fit` individuals strictly out-of-fit | Tests whether global `K <= 4` West-Eurasian crowding bottlenecks `atlas-catalog-v2` |

---

## 3. Pre-Registered Validation Gates (Module 0 — Run Before Scoring)

1. **Gate 0a (`AtlasStore` verification & toolkit versions):** `AtlasStore.load(..., verify_digests=True)` passes on `atlas-catalog-v2`; log exact versions of `adaptive_kinship` (`0.5.0`), `genetic_kinship` (`0.2.6`), `genetic_network` (`0.9.0`), `pattern_atlas` (`0.1.0`), and SHA-256 digests of all inputs in `outputs/inputs.tsv`.
2. **Gate 0b (Cross-dataset allele polarity concordance on `short_ld` markers):**
   - `tier1_full.npz` / `GH_272` vs. `merged_45panel_tarrega`: exact homozygote agreement `>= 99.5%` on overlapping ancient anchor `I13864.AG` across all `short_ld` TVs (`>= 50,000` shared calls) and Pearson `r >= 0.99` between `af_eur` and `1000G CEU/TSI` / `GH_272`.
   - `Bray_467` vs. `GH_272`: Pearson `r >= 0.99` across overlapping `short_ld` transversions.
   - `Behar/khazar3` vs. `1000G CEU/TSI` & `GH_272`: Pearson `r >= 0.99` on `NonJew_Europe` (`n = 138`) vs. `1000G CEU/TSI`, `r >= 0.97` on `Jew_Ashkenazi` (`n = 21`) vs. `GH_272` (matching Study 10 Gate 2a), and `0` strand-flip outliers across aligned unambiguous `short_ld` transversions.
   - Study 11 replay integrity: verify `selection.npz` reproduces exact `gh_n_ge10` counts for all `44` recurrent windows in `windows.tsv`.
   - Study 10 pocket carrier integrity: reproduce exact Study 09 `5,019` `AFR`-enriched `GH_272` SNPs (`968` TVs) and exact `gh_carriers_ge4` carrier counts for all `20` pockets `P01–P20`.
   - Any polarity failure aborts scoring immediately.

---

## 4. Pre-Registered Benchmark Modules

### Benchmark A — Pure Ancient Regional Separation on Full `1240K` `short_ld` Grids

Tests `atlas-catalog-v2` in its native ancient-DNA setting (zero array thinning; median `18` TVs per `0.5 cM` window).

1. **Template regional-specificity census (Task A1):** Across the `1,216` Study 11 templates (`320` windows) and `509` Study 10 templates (`135` windows), quantify for each template: (i) global East-vs-West or African-vs-Eurasian separation (`R^2` / `AUC`), and (ii) **sub-regional separation after residualizing out `LOCO_PCA` `PC1..PC10`** (East Eurasian: `Baikal` vs. `Mongolia_East` vs. `Northern_China [Shandong]`; African/Med: `SSA_WestCentral` vs. `SSA_EastSwahili` vs. `Nubia_Kulubnarti` vs. `Maghreb_Canaries` vs. `Punic_Greek_Med`). Compare `AtlasV2_ShortLD` (`M2`) vs. `RegionalFit_ShortLD` (`M3`) on **held-out non-`catalog` ancient individuals (`reference` + `fit` + uncataloged bundle rows)** alongside `catalog` individuals to detect any fit-split leakage.
2. **Per-locus (`6-cM` / `4-Mb`) regional classification above `LOCO_PCA` (Task A2):** For each regional pair (East Eurasian: `Baikal vs. Northern_China`, `Baikal vs. Mongolia`, `Mongolia vs. Northern_China`, `Mongolia_East vs. Northern_China`, `Mongolia_East vs. Mongolia_West`; African/Med: `SSA_WestCentral vs. SSA_EastSwahili`, `SSA_All vs. Nubia_Kulubnarti`, `SSA_All vs. Maghreb_Canaries`, `Maghreb_Canaries vs. Punic_Greek_Med`, `Punic_Greek_Med vs. Roman_Iberia_Italy`), evaluate **strictly out-of-fit** (`5`-fold site-stratified CV on held-out non-`catalog` + full-cohort CV, reporting both separately):
   - Local-only `AUC` (without `LOCO_PCA`) for `M1` (`SingleSNP` ridge/Naive-Bayes LLR on exact `short_ld` markers), `M2` (`AtlasV2_ShortLD` template posteriors), `M2-SHUFFLE` (`10` within-group marker-shuffle replicates), and `M3` (`RegionalFit_ShortLD`).
   - **Ancestry-controlled residual `AUC` and incremental log-likelihood lift above `M0` (`LOCO_PCA`)**: regress both class log-odds / features on `LOCO_PCA` `PC1..PC10` (and test within ancestry-matched / residualized scores) to measure whether local `short_ld` templates beat `SingleSNP` beyond genome-wide ancestry.

### Benchmark B — Study 11 East Eurasian Ashkenazi Diaspora Attribution (`44` Recurrent `6-cM` Windows)

Uses Study 11's frozen `44` recurrent windows (`320` `0.5 cM` `short_ld` windows) and `roster.tsv` (explicitly preserving Study 11's `date_review.tsv` warnings and `LiuFuNatComm2025` single-publication confound as caveats rather than claiming formal Study 11 publication verification):

1. **Module B1 — Broad East Eurasian signal recovery (positive control):** On `GH_272` carriers vs. non-carriers (both ALL `short_ld` TVs and strictly **reserve** `short_ld` TVs outside Study 08's discovery grid) and on independent `Bray_467` (calling Bray carriers on non-TV / `Bray ∩ GH_discovery` markers and scoring strictly on disjoint `Bray` `short_ld` TVs), compare broad East-vs-West discrimination (`M1` vs. `M2` vs. `M2-SHUFFLE` vs. `M3`) using delete-one-chromosome jackknife SEs.
2. **Module B2 — Objective split-half ancient-donor power calibration:** For each of the `4` qualifying primary (`Baikal/Mongolia`, `Baikal/Northern_China`, `Mongolia/Northern_China` `3000–1001 BCE` & `1000 BCE–399 CE`) and `2` key sensitivity (`Mongolia_East/Northern_China`, `Mongolia_East/Mongolia_West`) comparisons, partition each side's archaeological sites into `20` deterministic disjoint halves (`H1`, `H2`; seed `20261228`). Construct realistic heterozygous Ashkenazi carriers by blending a real ancient `H1` donor haplotype (`1` copy from `H1` + `1` Ashkenazi background copy, evaluated at both full `1240K` density and `GH_272` array density across the `44` windows), score against disjoint `H2` sites using `M1` (two-axis adjusted & LOCO-PCA adjusted `SingleSNP`), `M2` (`AtlasV2_ShortLD`), `M2-SHUFFLE`, and `M3` (`RegionalFit_ShortLD`), and report true-direction recovery power and standardized effect size (`Z = mean / jackknife_SE`) for every model.
3. **Module B3 — Real Ashkenazi diaspora attribution (`GH_272`, `Bray_467`, and medieval Jewish burials):** Score all `4` primary and `4` `Mongolia_East` sensitivity comparisons (plus narrow `<= 500`-yr bins and no-warning sensitivity) with `M1`, `M2`, `M2-SHUFFLE`, and `M3`, using site-weighted ancient means, both two-axis East–West adjustment and `LOCO_PCA` adjustment, delete-one-chromosome jackknife SEs, exact $2^C$ chromosome sign-flip p-values, and `2,000` joint carrier-label permutations (checking family-wise FPR `<= 0.05`). Also score the full-`1240K` medieval Jewish burials (`Erfurt-EU`, `Erfurt-ME`, `Norwich`, `Tàrrega`) on the `320` `short_ld` windows without array thinning.

### Benchmark C — Study 10 Afro-Mediterranean Ground-Truth Pockets (`P01–P20`, `135` `0.5 cM` Windows)

1. **Module C1 — Unimputed medieval Jewish founder-carrier recovery (`32` burials, full `1240K` raw TVs):** Without `GLIMPSE2` imputation, rank all `32` medieval Jewish burials (`Erfurt`, `Norwich`, `Tàrrega`) inside each of the `6` verified medieval founder pockets (`P02`, `P04`, `P07`, `P08`, `P14`, `P18` — `11` verified carrier instances total from Study 10 `exp2_medieval_jewish_pockets.tsv`) using African-enriched `M1` (`SingleSNP`), `M2` (`AtlasV2_ShortLD`), `M2-SHUFFLE`, and `M3` (`RegionalFit_ShortLD`), measuring exact carrier-vs-noncarrier `AUC` and top-rank recovery across all `32` burials (as well as cross-matching medieval raw TV profiles to `GH_272` Ashkenazi pocket carriers and `Behar/khazar3` diaspora carriers).
2. **Module C2 — Ancient African & circum-Mediterranean origin separation across `P01–P20`:** Evaluate how well `M1`, `M2`, `M2-SHUFFLE`, and `M3` separate West/Central African vs. East African/Swahili vs. Nubian vs. North African (`maghreb_canaries`) vs. Punic/Mediterranean (`punic_greek_med`) affinity on the `GH_272` pocket carriers and the `6` verified medieval founder pockets (controlling for `LOCO_PCA`).
3. **Module C3 — Native `atlas-catalog-v2` cross-scale graph audit:** Query the `20` native `grch37_jewish_imputed` `ibd_clade` cores in `atlas-catalog-v2` overlapping `P01–P20` and check whether their prebuilt `contains_scale`, `flank_short_ld_left/right`, and `cross_scale_branch` edges link directly to African-enriched `short_ld` templates in the store.

---

## 5. Pre-Registered Decision Criteria and Limitations

- **Evidence of genuine multi-marker `short_ld` lift:** `M2` (or `M3`) must improve regional separation or split-half donor power over **both** `M1` (`SingleSNP` on identical markers with identical ancestry adjustment) **and** `M2-SHUFFLE` (within-group marker-shuffled LD ablation) consistently across chromosomes/pockets (paired test `p < 0.05` and positive lift on held-out non-`catalog` samples).
- **Evidence of prebuilt global catalog utility (`M2` vs. `M3`):** Comparing `M2` (`AtlasV2_ShortLD`) against `M3` (`RegionalFit_ShortLD`) separates algorithm value from prebuilt-catalog coverage: if `M3 > M2` while `M3 > M1`, regional/stratified template libraries are warranted; if `M2 ≈ M3 > M1`, the global `atlas-catalog-v2` library already carries the relevant patterns; if `M1 >= M2, M3` (or `M2 ≈ M2-SHUFFLE`), `0.5 cM` `1240K` transversion templates act primarily as marginal allele-frequency summaries rather than adding multi-marker haplotype resolution beyond single SNPs + LOCO PCA.
- **Preserved biological caveats:** This study evaluates differential regional allele/haplotype sharing and method performance. For Study 11's Shandong comparisons, `LiuFuNatComm2025` supplies all qualifying capture burials (laboratory and regional effects inseparable) and `date_review.tsv` radiocarbon warnings remain unverified against primary papers here; positive regional estimates remain conditional on those Study 11 caveats. Missing calls or insufficient marker coverage yield abstentions rather than negative claims.
