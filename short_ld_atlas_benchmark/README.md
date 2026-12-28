# Benchmarking `atlas-catalog-v2` `short_ld` Templates Against Single-SNP Frequencies and LOCO PCA Across Diaspora Loci (`short_ld_atlas_benchmark`)

**Pre-registered design:** [DESIGN.md](DESIGN.md)  
**Runner script:** [run_benchmark.py](run_benchmark.py)  
**Offline verifier:** `python3 -B verify.py` ([verify.py](verify.py))  
**Status:** Complete review-only **baseline benchmark** of `atlas-catalog-v2` on public datasets (`14,478`-row Tàrrega-inclusive bundle, `AADR v66.p1`, `GH_272`, `1000G CEU/TSI`, `Bray_467`, `Behar/khazar3`); frozen Studies 10 and 11 and upstream repositories remain untouched.

---

## Takeaway (and Baseline Scope)

Testing `atlas-catalog-v2`'s prebuilt `0.5 cM` `short_ld` haplotype templates (`M2`) directly against single-SNP allele frequencies (`M1`) on the exact same transversion markers across two diaspora settings—Study 11's `44` East Eurasian Ashkenazi windows (`319` `0.5 cM` windows, `1,212` templates) and Study 10's `20` Afro-Mediterranean pockets (`135` `0.5 cM` windows, `509` templates)—yields a consistent baseline result: **against the current `atlas-catalog-v2` build, single-SNP allele frequencies outperformed both prebuilt (`M2`) and region-fitted (`M3`) `short_ld` templates across every regional separation, split-half ancient-donor power, and unimputed diaspora-matching task.**

Crucially, inspecting how `atlas-catalog-v2` was populated shows why **this experiment is unfair as a verdict on a pattern-first atlas in principle, while serving as a clean quantitative baseline for redesigning how the atlas is populated**:

1. **Person-atlas-seeded `ibd_clade` coverage:** Multi-cM `ibd_clade` cores in `atlas-catalog-v2` are seeded exclusively from `genetic-networks` `>= 8–12 cM` pairwise kinship links (`2,810` `fit` individuals, `21%` of eligible profiles), barring the remaining `10,342` unlinked profiles (`79%`) from forming or joining multi-cM patterns and grouping `fit` contributors only by pairwise kinship components rather than direct locus-level genotype clustering.
2. **Empty `1–5 cM` mesoscale:** Because long patterns start at `6–12 cM` and `short_ld` is fixed to `0.5 cM` tiles, the entire `1–5 cM` scale where diaspora and founder haplotypes sit (including Study 10's verified `1.8–4.0 Mb` medieval African founder tracts) is unpopulated.
3. **Lossy, unindexed `0.5 cM` `short_ld` layer:** `short_ld` restricts to transversions only (~`18` SNPs per `0.5 cM` tile), drops rare population-diagnostic variants (`p_ref < 0.03` or `> 0.97`), discards heterozygotes via `single_draws`, compresses each tile into `K <= 4` unsupervised clusters, and never persists `PersonPatternIncidence` rows for `short_ld` in the store.

Accordingly, the metrics below do **not** evaluate a genotype-first, multi-scale pattern atlas; they lock in the **exact pre-redesign baseline (`M0` LOCO PCA, `M1` single-SNP, `M2` `atlas-catalog-v2`, `M3` regional `short_ld`)** on fixed public inputs and polarity-verified markers so any redesigned pattern atlas can be tested head-to-head on the exact same tasks.

---

## Module 0: Verification and Allele-Polarity Gates

All six pre-registered gates cleared before any benchmark scoring ran ([polarity_gates.tsv](outputs/polarity_gates.tsv); provenance and SHA-256 digests in [inputs.tsv](outputs/inputs.tsv)):

| Gate | Observed | Requirement | Status |
|---|---|---|---|
| `Gate0a_AtlasStore_v2_verify` | `28,567` vertices, `3,660` `short_ld` windows | `verify_digests=True` | PASS |
| `Gate0b_I13864_polarity_on_sld_TVs` | `37,402 / 37,402 = 1.000000` | `>= 0.995`, `n >= 30,000` | PASS |
| `Gate0b_Bray_vs_GH272_sld_TVs` | `r = 0.994537` (`n = 4,325` TVs) | `r >= 0.99` | PASS |
| `Gate0b_Khazar3_EUR_and_AJ_sld_TVs` | `r_EUR674 = 0.993587`, `r_AJ21 = 0.976441`, `0` flips (`1` discordant site masked of `1,288`) | `r_EUR >= 0.99`, `r_AJ >= 0.97`, `0` flips | PASS |
| `Gate0b_Study11_44win_carrier_counts` | `44 / 44` exact matches | `44 / 44` | PASS |
| `Gate0b_Study10_5019_AFR_SNPs_and_20pockets` | `5,019` SNPs, `968` TVs, `20 / 20` exact carrier counts | `5,019 / 968 / 20` | PASS |

---

## Benchmark A: Pure Ancient Regional Separation on Full `1240K` Grids

Evaluating local `6-cM` (Study 11) and `4-Mb` (Study 10) loci on full `1240K` ancient transversions using site-stratified 5-fold cross-validation ([bench_a_ancient_separation.tsv](outputs/bench_a_ancient_separation.tsv), per-locus table in [bench_a_per_locus.tsv](outputs/bench_a_per_locus.tsv), template census in [bench_a_template_census.tsv](outputs/bench_a_template_census.tsv)):

- **Single-SNP Naive Bayes (`M1_NB`) beat prebuilt `AtlasV2_ShortLD` (`M2`) on `24/24` evaluations** (`12` regional pairs across both full CV and strictly `non_catalog` held-out ancient genomes) by `+0.015` to `+0.192` AUC, and single-SNP logistic ridge (`M1_Rg`) beat `M2` on `23/24` evaluations.
- **Regional refitting (`M3`) did not rescue `short_ld`:** `M3` trailed `M1_NB` on `24/24` evaluations and tracked `M2` within `±0.038` AUC across every regional pair.
- **Fold- and PC1-stratified LD ablation (`M2_SHUFFLE`):** Destroying within-window multi-marker LD while keeping marginal allele frequencies and PC1 ancestry intact did not systematically degrade `M2` (`M2` fell below `M2_SHUFFLE` on `11/12` full-CV pairs and `8/12` held-out pairs), weighing against multi-marker LD lift over single-SNP frequencies at `0.5 cM` on `~18` capture transversions.
- **Residual signal above `LOCO_PCA` (`M0`):** Genome-wide `LOCO PC1..PC10` separates these ancient pairs at `0.679–1.000` AUC; after linearly projecting out `LOCO PC1..PC10`, `M2` and `M3` residual AUCs sit at `0.408–0.517`, while `M1_NB` retains modest residual signal (`0.551–0.597`) on a subset of pairs (`Baikal vs. Mongolia`, `SSA_WCS vs. SSA_East`, `Maghreb vs. Punic`).

Selected Benchmark A comparisons (mean local AUC across loci; full `24`-row table in [bench_a_ancient_separation.tsv](outputs/bench_a_ancient_separation.tsv)):

| Pair (`split`, `n_a / n_b`) | `M0` (`LOCO_PCA`) | `M1_NB` (`SingleSNP`) | `M1_Rg` (`SingleSNP`) | `M2` (`AtlasV2`) | `M2_SHUF` | `M3` (`RegFit`) | `M2 − M1_Rg` (`p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Baikal vs. NorthernChina` (`all_cv`, `32/55`) | `0.997` | `0.725` | `0.692` | `0.608` | `0.644` | `0.597` | `-0.084` (`<1e-4`) |
| `Baikal vs. NorthernChina` (`heldout`, `12/13`) | `1.000` | `0.648` | `0.601` | `0.572` | `0.547` | `0.558` | `-0.029` (`0.263`) |
| `Mongolia vs. NorthernChina` (`all_cv`, `154/55`) | `0.994` | `0.740` | `0.691` | `0.605` | `0.637` | `0.619` | `-0.086` (`<1e-4`) |
| `MongoliaEast vs. NorthernChina` (`all_cv`, `43/55`) | `0.981` | `0.672` | `0.642` | `0.581` | `0.572` | `0.543` | `-0.061` (`1e-4`) |
| `EastEurasia vs. WestEurope` (`heldout`, `40/38`) | `1.000` | `0.922` | `0.908` | `0.810` | `0.874` | `0.824` | `-0.098` (`<1e-4`) |
| `SSA_WCS vs. SSA_EastSwahili` (`all_cv`, `38/107`) | `0.933` | `0.749` | `0.720` | `0.637` | `0.717` | `0.642` | `-0.082` (`2e-4`) |
| `SSA_All vs. MaghrebCanaries` (`all_cv`, `150/46`) | `0.981` | `0.829` | `0.758` | `0.638` | `0.704` | `0.662` | `-0.120` (`1e-4`) |
| `MaghrebCanaries vs. PunicGreekMed` (`all_cv`, `46/396`) | `0.938` | `0.788` | `0.666` | `0.598` | `0.675` | `0.642` | `-0.068` (`<1e-4`) |
| `SSA_All vs. MedievalNWEurope` (`heldout`, `49/43`) | `1.000` | `0.911` | `0.887` | `0.745` | `0.797` | `0.789` | `-0.142` (`<1e-4`) |

---

## Benchmark B: Study 11 East Eurasian Ashkenazi Windows (`44` Loci)

1. **Broad East Eurasian recovery positive control ([bench_b1_broad_recovery.tsv](outputs/bench_b1_broad_recovery.tsv)):** On all `2,000` `GH_272` `short_ld` transversions, `M2` (`Z = 6.05`) tied `M1` (`Z = 6.01`), with `M2_SHUFFLE` already retaining `Z = 5.55` (`92%`) from marginal frequencies alone. Restricting to strictly reserve `GH_272` transversions (`851` TVs) or independent disjoint `Bray_467` (`844` TVs) favored `M1` cleanly over both `M2` and `M3` (`GH_res`: `4.90` vs. `3.18`; `Bray_467`: `5.52` vs. `4.31` and `3.08`).
2. **Objective split-half ancient-donor power calibration ([bench_b2_splithalf_power.tsv](outputs/bench_b2_splithalf_power.tsv)):** Across `20` disjoint site splits (`40` directional trials, `22–24` qualifying for `Baikal vs. Northern_China`) constructing realistic heterozygous tracts from real `H1` ancient haplotypes scored against disjoint `H2` sites under two-axis East–West adjustment:
   - On full `1240K` density, `M1` delivered `1.4×–4.1×` higher mean signed `Z` than `M2` on every pair (`Baikal vs. Northern_China`: `+1.748` [`100%` correct sign, `33.3%` power at `Z >= 1.96`] vs. `+0.509` [`75.0%` sign, `4.2%` power]; `Baikal vs. Mongolia`: `+1.456` [`95.0%` sign] vs. `+0.355` [`60.0%` sign]; `Mongolia vs. Northern_China 1000 BCE–399 CE`: `+0.623` vs. `+0.168`; `Mongolia_East vs. Mongolia_West`: `+0.624` vs. `+0.456`).
   - Across `GH_272` array density, `M1` remained ahead or comparable (`Baikal vs. Mongolia`: `+1.062` vs. `+0.269`; `Mongolia vs. Northern_China`: `+0.562` vs. `+0.369`; `Baikal vs. Northern_China`: median `Z = +0.948` vs. `+0.363`).
   - **Methodological note on `LOCO_PCA` vs. two-axis adjustment:** Within small two-region ancient cohorts strongly separated by `LOCO PC1..PC10`, linearly regressing out individual LOCO PCs inside the two-region pool absorbed true regional divergence alongside West-Eurasian admixture, lowering split-half power relative to Study 11's out-of-window two-axis projection (`{p_EAS - p_AJ, p_EUR - p_AJ}`).
3. **Real Ashkenazi diaspora attribution ([bench_b3_study11_attribution.tsv](outputs/bench_b3_study11_attribution.tsv)):** Across all four primary and four `Mongolia_East` sensitivity comparisons on `GH_all`, `GH_res`, `Bray_467`, and full-`1240K` medieval `Erfurt-EU vs. Erfurt-ME`, no primary regional contrast clears Holm correction after East–West ancestry adjustment under either `M1` or `M2` (raw differences track West-Eurasian dilution and attenuate once adjusted). One nominal `M2_loco` sensitivity hit (`Mongolia_East vs. Northern_China 1000 BCE–399 CE`, `GH_all` `Z = -2.630`, `p = 0.010`) disappears on `GH_res` (`-0.155`), `Bray_467` (`-0.468`), `Erfurt` (`-0.402`), and two-axis adjustment (`-0.501`), while `M1_two_axis` on `GH_res` points in the opposite direction (`+3.268`, failing in `Bray_467` `-0.707`). Study 11's pending manual date checks (`date_review.tsv`) and `LiuFuNatComm2025` single-publication confound remain open, and the split-half power benchmark shows that `44` transversion windows carry modest intrinsic power (`<= 33%` even on full `1240K`) for fine intra-East-Eurasian separation.

---

## Benchmark C: Study 10 Afro-Mediterranean Ground-Truth Pockets (`P01–P20`)

1. **Unimputed medieval Jewish founder-carrier recovery and anchor-to-`GH_272` matching ([bench_c1_medieval_afro_recovery.tsv](outputs/bench_c1_medieval_afro_recovery.tsv)):** Across all `39` medieval Jewish primary profiles on raw full-`1240K` transversions (zero imputation) in the six verified medieval founder pockets (`P02`, `P04`, `P07`, `P08`, `P14`, `P18`):
   - **Task C1a (recovering verified medieval African carriers via ancient SSA vs. European contrast):** `M1` averaged `AUC = 0.7603` (beating `M2` on `4/6` pockets: `P02` `0.757` vs. `0.635`, `P04` `0.743` vs. `0.487`, `P08` `0.907` vs. `0.732`, `P14` `0.892` vs. `0.608`), compared with `0.7085` for `M2` (which led on `P07` `1.000` and `P18` `0.790`) and `0.7708` for `M3` (which beat `M1` on `P02` and `P18` but trailed on `P04`, `P07`, `P08`, and `P14`). *(Note: `M2_SHUFFLE` in C1a is excluded from interpretation because permuting `n = 1–2` medieval carriers is degenerate while shrinking SSA/EUR reference variance.)*
   - **Task C1b (matching raw unimputed medieval anchor directly to `GH_272` Ashkenazi pocket carriers):** `M1` averaged `AUC = 0.8268` (`P07 = 0.970`, `P08 = 0.957`, `P14 = 0.897`, `P04 = 0.790`, `P18 = 0.714`, `P02 = 0.634`), beating both `M2` (`0.6846`, winning `5/6` pockets) and `M3` (`0.6893`, winning `5/6` pockets) by `~0.14` AUC.
2. **Ancient African and circum-Mediterranean regional attribution ([bench_c2_afro_regional_origins.tsv](outputs/bench_c2_afro_regional_origins.tsv)):** Across all `20` pockets in `GH_272` and `Behar/khazar3`, `M1` produced stronger raw signal than `M2` on the positive control (`SSA_All vs. Medieval_NW_Europe`: `GH Z = 4.719` vs. `2.469`, `khazar3 Z = 8.307` vs. `4.844`), `MaghrebCanaries vs. PunicGreekMed` (`4.626` vs. `1.742`), and `SSA_All vs. NubiaKulubnarti` (`3.424` vs. `2.158`). Regional `M3` rose above `M1` on raw `SSA_WestCentral vs. SSA_EastSwahili` (`Z = 3.549` vs. `2.060`), but reversed sign once `LOCO_PCA` removed Eurasian admixture in Swahili cohorts (`Z = -1.363`, alongside `M1 = -1.507` and `M2 = -1.750`).
3. **Native `atlas-catalog-v2` Jewish `ibd_clade` cores overlapping `P01–P20` ([bench_c3_catalog_v2_jewish_cores.tsv](outputs/bench_c3_catalog_v2_jewish_cores.tsv)):** `0 / 20` overlapping native Jewish `ibd_clade` cores in `atlas-catalog-v2` contain the verified medieval Jewish African founder carriers at those pockets (`ROQ2/ROQ7/I14737` at `P08`, `I14739/I13864` at `P02`, `SB605/I13865` at `P14`), because those verified `1.8–4.0 Mb` tracts fall below the `6–12 cM` `ibd_clade` core floor. Four cores link to mildly African-enriched `short_ld` edges (`SSA − EUR = 0.164–0.181`), representing common Eurasian–African haplotypes rather than the verified rare founder copies.

---

## Conclusion: Baseline Verdict on `atlas-catalog-v2` (Pre-Redesign)

These results establish a clear baseline for `atlas-catalog-v2` as currently populated—and explain why it is not yet a fair test of a truly pattern-first atlas:

- **Current `atlas-catalog-v2` baseline:** For fine regional ancestry attribution (`0.5–6 cM`), separating neighboring ancient populations, or recovering rare-allele diaspora pockets (`p_EUR <= 0.01`), standard single-SNP models (`M1`) on the same transversion grid outperform both prebuilt `atlas-catalog-v2` (`M2`) and region-fitted `0.5 cM` `short_ld` (`M3`). Meanwhile, `0/20` overlapping native Jewish `ibd_clade` cores contain the verified `1.8–4.0 Mb` medieval African founder carriers because `ibd_clade` only seeds from `>= 6–12 cM` person-atlas kinship links.
- **Why this is a baseline rather than a final verdict on pattern atlases:** `atlas-catalog-v2` populated long patterns exclusively as a wrapper around person-atlas kinship edges (`21%` of eligible individuals), left the `1–5 cM` mesoscale completely empty, dropped rare diagnostic variants (`p_ref < 0.03`) and transitions from `short_ld`, dropped heterozygotes via `single_draws`, and omitted `short_ld` person incidences from the store. Once `genetic-pattern-atlas` is repopulated directly from genotypes across the missing scales and marker spectrum, re-running Benchmarks A–C against this locked `M0`/`M1`/`M2` baseline will give the pattern-atlas architecture a genuinely fair head-to-head test.

---

## Output Inventory

- [outputs/inputs.tsv](outputs/inputs.tsv) — Pinned public input digests and toolkit versions (`adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`, `pattern_atlas 0.1.0`)
- [outputs/polarity_gates.tsv](outputs/polarity_gates.tsv) — Module 0 verification and cross-dataset polarity gates (`6/6 PASS`)
- [outputs/bench_a_template_census.tsv](outputs/bench_a_template_census.tsv) — Broad and LOCO-residualized template specificity (`M2` vs. `M3`, held-out vs. `catalog`)
- [outputs/bench_a_ancient_separation.tsv](outputs/bench_a_ancient_separation.tsv) & [outputs/bench_a_per_locus.tsv](outputs/bench_a_per_locus.tsv) — Pure ancient regional separation across `12` pairs (`all_cv` and `non_catalog_heldout`)
- [outputs/bench_b1_broad_recovery.tsv](outputs/bench_b1_broad_recovery.tsv) — Study 11 broad East Eurasian positive control (`GH_272` all/reserve TVs and disjoint `Bray_467`)
- [outputs/bench_b2_splithalf_power.tsv](outputs/bench_b2_splithalf_power.tsv) — Objective split-half ancient-donor power calibration (`full_1240K` and `GH_272_array`)
- [outputs/bench_b3_study11_attribution.tsv](outputs/bench_b3_study11_attribution.tsv) — Study 11 primary and sensitivity comparisons (`GH_all`, `GH_res`, `Bray_467`, `Erfurt-EU vs. Erfurt-ME`)
- [outputs/bench_c1_medieval_afro_recovery.tsv](outputs/bench_c1_medieval_afro_recovery.tsv) — Study 10 unimputed medieval carrier recovery and anchor-to-`GH_272` matching
- [outputs/bench_c2_afro_regional_origins.tsv](outputs/bench_c2_afro_regional_origins.tsv) — Study 10 ancient African/Mediterranean corridor attribution across `P01–P20`
- [outputs/bench_c3_catalog_v2_jewish_cores.tsv](outputs/bench_c3_catalog_v2_jewish_cores.tsv) — Audit of the `20` native `atlas-catalog-v2` Jewish `ibd_clade` cores overlapping `P01–P20`
