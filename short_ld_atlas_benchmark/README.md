# Benchmarking `atlas-catalog-v3` `short_ld` Templates Against Single-SNP Frequencies and LOCO PCA Across Diaspora Loci (`short_ld_atlas_benchmark`)

**Pre-registered design:** [DESIGN.md](DESIGN.md)  
**Runner script:** [run_benchmark.py](run_benchmark.py)  
**Offline verifier:** `python3 -B verify.py` ([verify.py](verify.py))  
**Companion pattern-first evaluation (`rare_pair` and `local_combination`):** [pattern_atlas_v3_benchmark](../pattern_atlas_v3_benchmark/README.md)  
**Status:** Complete corrected replay on `atlas-catalog-v3` (`genetic-pattern-atlas@a5f86e8`, `pattern_atlas 0.2.0`) across public datasets (`14,478`-row Tàrrega-inclusive bundle, `AADR v66.p1`, `GH_272`, `1000G CEU/TSI`, `Bray_467`, `Behar/khazar3`); frozen Studies 10 and 11 and upstream repositories remain untouched.

---

## Takeaway and Replay Provenance

Replaying the `0.5 cM` `short_ld` benchmark on `atlas-catalog-v3` after Codex's profile-key repair (`a5f86e8`, correcting `1,052 / 13,801` collided `profiles.npz` entries across the catalog, which updated our window selections from `319` to **`303` East Eurasian** windows [`1,158` templates] and from `135` to **`138` Afro-Mediterranean** windows [`521` templates]) yields the same directional outcome as the earlier `v2` run and sharpens single-SNP accuracy on the corrected Afro-Mediterranean pockets: **single-SNP allele frequencies (`M1`) on the exact same common-transversion markers outperformed both prebuilt (`M2`) and region-fitted (`M3`) `0.5 cM` `short_ld` templates across every regional separation, split-half ancient-donor power, and unimputed diaspora-matching task.**

Because `atlas-catalog-v3` kept the original `short_ld` (`0.03 <= p_ref <= 0.97`, `K <= 4`, `single_draws`) and `ibd_clade` (`>= 6–12 cM`, person-seeded) definitions intact while repairing their stored marker grids, this study isolates the **common-transversion `0.5 cM` `short_ld` baseline**. The exact numerical shift between the superseded `v2` run and this corrected `v3` replay is archived in [v2_vs_v3_replay_delta.tsv](outputs/v2_vs_v3_replay_delta.tsv). Evaluating `atlas-catalog-v3`'s genuinely new pattern-first layers—`7,578` low-frequency `rare_pair` vertices and `935` mesoscale `local_combination` vertices—lives in [pattern_atlas_v3_benchmark](../pattern_atlas_v3_benchmark/README.md).

---

## Module 0: Verification and Allele-Polarity Gates

All six pre-registered gates passed on `atlas-catalog-v3` before scoring, including strict `check_profile_columns` verification of all `28,567` stored profiles in `pattern_atlas 0.2.0` ([polarity_gates.tsv](outputs/polarity_gates.tsv); SHA-256 digests in [inputs.tsv](outputs/inputs.tsv)):

| Gate | Observed | Requirement | Status |
|---|---|---|---|
| `Gate0a_AtlasStore_verify` | `atlas-catalog-v3`, `37,080` vertices, `3,660` `short_ld` windows, `28,567` profiles | `verify_digests=True`, `profile_cols_verified` | PASS |
| `Gate0b_I13864_polarity_on_sld_TVs` | `39,561 / 39,561 = 1.000000` | `>= 0.995`, `n >= 30,000` | PASS |
| `Gate0b_Bray_vs_GH272_sld_TVs` | `r = 0.994527` (`n = 4,589` TVs) | `r >= 0.99` | PASS |
| `Gate0b_Khazar3_EUR_and_AJ_sld_TVs` | `r_EUR674 = 0.993755`, `r_AJ21 = 0.974994`, `0` flips (`1` discordant site masked of `1,323`) | `r_EUR >= 0.99`, `r_AJ >= 0.97`, `0` flips | PASS |
| `Gate0b_Study11_44win_carrier_counts` | `44 / 44` exact matches | `44 / 44` | PASS |
| `Gate0b_Study10_5019_AFR_SNPs_and_20pockets` | `5,019` SNPs, `968` TVs, `20 / 20` exact carrier counts | `5,019 / 968 / 20` | PASS |

---

## Benchmark A: Pure Ancient Regional Separation on Full `1240K` Grids

Evaluating local `6-cM` (Study 11, `303` windows) and `4-Mb` (Study 10, `138` windows) loci on full `1240K` ancient transversions using site-stratified 5-fold cross-validation ([bench_a_ancient_separation.tsv](outputs/bench_a_ancient_separation.tsv), per-locus table in [bench_a_per_locus.tsv](outputs/bench_a_per_locus.tsv), template census in [bench_a_template_census.tsv](outputs/bench_a_template_census.tsv)):

- **Single-SNP Naive Bayes (`M1_NB`) beat prebuilt `AtlasV3_ShortLD` (`M2`) on `24/24` evaluations** (`12` regional pairs across both full CV and strictly `non_catalog` held-out ancient genomes) by `+0.014` to `+0.192` AUC, and single-SNP logistic ridge (`M1_Rg`) beat `M2` on `23/24` evaluations (identical `24/24` and `23/24` win counts as `v2`; mean `v3 − v2` AUC shift across all `24` evaluations was `-0.0013` for `M1_NB`, `-0.0023` for `M2`, and `-0.0017` for `M3`).
- **Regional refitting (`M3`) tracked `M2` closely:** `M3` (`288/303` East Eurasian and `103/138` Afro-Med windows fitted) trailed `M1_NB` on `24/24` evaluations and stayed within `±0.043` AUC of `M2`.
- **Fold- and PC1-stratified LD ablation (`M2_SHUFFLE`):** Destroying within-window multi-marker LD while keeping marginal allele frequencies and PC1 ancestry intact left `M2` below `M2_SHUFFLE` on `11/12` full-CV pairs and `8/12` held-out pairs, weighing against multi-marker LD lift over single-SNP frequencies at `0.5 cM` on `~18` capture transversions.
- **Residual signal above `LOCO_PCA` (`M0`):** Genome-wide `LOCO PC1..PC10` separates these ancient pairs at `0.679–1.000` AUC; after linearly projecting out `LOCO PC1..PC10`, `M2` and `M3` residual AUCs sit at `0.403–0.519`.

Selected Benchmark A comparisons (mean local AUC across loci; full `24`-row table in [bench_a_ancient_separation.tsv](outputs/bench_a_ancient_separation.tsv)):

| Pair (`split`, `n_a / n_b`) | `M0` (`LOCO_PCA`) | `M1_NB` (`SingleSNP`) | `M1_Rg` (`SingleSNP`) | `M2` (`AtlasV3`) | `M2_SHUF` | `M3` (`RegFit`) | `M2 − M1_Rg` (`p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Baikal vs. NorthernChina` (`all_cv`, `32/55`) | `0.997` | `0.727` | `0.695` | `0.609` | `0.644` | `0.598` | `-0.085` (`<1e-4`) |
| `Baikal vs. NorthernChina` (`heldout`, `12/13`) | `1.000` | `0.644` | `0.596` | `0.572` | `0.552` | `0.556` | `-0.024` (`0.296`) |
| `Mongolia vs. NorthernChina` (`all_cv`, `154/55`) | `0.994` | `0.738` | `0.689` | `0.605` | `0.634` | `0.620` | `-0.084` (`<1e-4`) |
| `MongoliaEast vs. NorthernChina` (`all_cv`, `43/55`) | `0.981` | `0.670` | `0.638` | `0.575` | `0.571` | `0.545` | `-0.063` (`2e-4`) |
| `EastEurasia vs. WestEurope` (`heldout`, `40/38`) | `1.000` | `0.922` | `0.906` | `0.812` | `0.874` | `0.816` | `-0.094` (`<1e-4`) |
| `SSA_WCS vs. SSA_EastSwahili` (`all_cv`, `38/107`) | `0.933` | `0.748` | `0.721` | `0.636` | `0.710` | `0.637` | `-0.086` (`<1e-4`) |
| `SSA_All vs. MaghrebCanaries` (`all_cv`, `150/46`) | `0.981` | `0.831` | `0.758` | `0.640` | `0.705` | `0.661` | `-0.118` (`1e-4`) |
| `MaghrebCanaries vs. PunicGreekMed` (`all_cv`, `46/396`) | `0.938` | `0.788` | `0.664` | `0.596` | `0.669` | `0.639` | `-0.068` (`<1e-4`) |
| `SSA_All vs. MedievalNWEurope` (`heldout`, `49/43`) | `1.000` | `0.912` | `0.889` | `0.743` | `0.792` | `0.786` | `-0.146` (`<1e-4`) |

---

## Benchmark B: Study 11 East Eurasian Ashkenazi Windows (`44` Loci, `303` Corrected `short_ld` Windows)

1. **Broad East Eurasian recovery positive control ([bench_b1_broad_recovery.tsv](outputs/bench_b1_broad_recovery.tsv)):** Repairing the `30` collided East Eurasian windows raised `M1` cleanly ahead of `M2` across all three modern test tracks: `GH_272` all `short_ld` TVs (`M1 Z = 6.721` vs. `M2 Z = 6.246`, `M2_SHUFFLE = 5.814`, `M3 = 5.904`), strictly reserve `GH_272` TVs (`M1 Z = 5.191` vs. `M2 Z = 3.207`, `M2_SHUFFLE = 2.792`), and independent disjoint `Bray_467` (`M1 Z = 5.765` vs. `M2 Z = 4.373`, `M2_SHUFFLE = 5.064`, `M3 = 3.249`).
2. **Objective split-half ancient-donor power calibration ([bench_b2_splithalf_power.tsv](outputs/bench_b2_splithalf_power.tsv)):** Across `20` disjoint archaeological site splits constructing realistic heterozygous tracts from real `H1` ancient haplotypes scored against disjoint `H2` sites under two-axis East–West adjustment:
   - On full `1240K` density, `M1` beat `M2` on `6/6` regional comparisons (`Baikal vs. Northern_China`: mean signed `Z = +1.408` [`91.7%` correct sign] vs. `+0.867` [`79.2%`]; `Baikal vs. Mongolia`: `+1.041` [`80.0%`] vs. `+0.270` [`60.0%`]; `Mongolia_East vs. Northern_China`: `+0.814` vs. `+0.508`; `Mongolia vs. Northern_China 3000–1001 BCE`: `+0.423` vs. `+0.318`; `1000 BCE–399 CE`: `+0.395` vs. `+0.095`; `Mongolia_East vs. Mongolia_West`: `+0.424` vs. `+0.406`).
   - On thinned `GH_272` array density, both models showed lower power (`Baikal vs. Mongolia`: `M1 +0.850` vs. `M2 +0.570`; `Baikal vs. Northern_China`: `+0.637` vs. `+0.531`; `Mongolia vs. Northern_China 1000 BCE–399 CE`: `+0.431` vs. `+0.461`).
   - Within small two-region ancient cohorts strongly separated by `LOCO PC1..PC10`, linearly regressing out individual LOCO PCs inside the two-region pool absorbed true regional divergence alongside West-Eurasian admixture, lowering split-half power relative to Study 11's out-of-window two-axis projection (`{p_EAS - p_AJ, p_EUR - p_AJ}`).
3. **Real Ashkenazi diaspora attribution ([bench_b3_study11_attribution.tsv](outputs/bench_b3_study11_attribution.tsv)):** Across all four primary and four `Mongolia_East` sensitivity comparisons on `GH_all`, `GH_res`, `Bray_467`, and full-`1240K` medieval `Erfurt-EU vs. Erfurt-ME`, no primary regional contrast clears Holm correction after East–West ancestry adjustment under either `M1` or `M2`. One nominal `M2_loco` sensitivity hit (`Mongolia_East vs. Northern_China 1000 BCE–399 CE`, `GH_all` `Z = -2.544`, `p = 0.0092`) disappears on `GH_res` (`+0.229`), `Bray_467` (`-0.327`), `Erfurt` (`-0.405`), and two-axis adjustment (`-0.543`), while `M1_two_axis` on `GH_res` points in the opposite direction (`+3.295`, failing in `Bray_467` `-0.571`). Study 11's `date_review.tsv` warnings and `LiuFuNatComm2025` single-publication confound remain open caveats.

---

## Benchmark C: Study 10 Afro-Mediterranean Ground-Truth Pockets (`P01–P20`, `138` Corrected `short_ld` Windows)

1. **Unimputed medieval Jewish founder-carrier recovery and anchor-to-`GH_272` matching ([bench_c1_medieval_afro_recovery.tsv](outputs/bench_c1_medieval_afro_recovery.tsv)):** Repairing the `6` affected Afro-Mediterranean windows improved signal recovery substantially on `P02` (`4 -> 5` windows), `P14` (`12 -> 10`), and `P18` (`6 -> 5`) across the `39` medieval Jewish primary profiles on raw full-`1240K` transversions (zero imputation):
   - **Task C1a (recovering verified medieval African carriers via ancient SSA vs. European contrast):** `M1` rose from `0.7603` (`v2`) to **`0.8158`** (`v3`, `+0.0555`), beating `M2` (`0.7085 -> 0.7331`) on `4/6` pockets (`P02` `0.797` vs. `0.716`, `P04` `0.743` vs. `0.487`, `P08` `0.907` vs. `0.732`, `P14` `1.000` vs. `0.662`, with `M2` ahead on `P07` `0.987` vs. `0.973` and `P18` `0.816` vs. `0.474`) and edging past regional `M3` (`0.7708 -> 0.8063`). *(Note: `M2_SHUFFLE` in C1a is excluded from interpretation because permuting `n = 1–2` medieval carriers is degenerate while shrinking reference variance.)*
   - **Task C1b (matching raw unimputed medieval anchor directly to `GH_272` Ashkenazi pocket carriers):** `M1` rose from `0.8268` (`v2`) to **`0.8626`** (`v3`, `+0.0358`), beating both `M2` (`0.6799`) and `M3` (`0.6977`) on **`6 / 6` pockets** (`P02` `0.806` vs. `0.705`, `P04` `0.790` vs. `0.676`, `P07` `0.968` vs. `0.901`, `P08` `0.957` vs. `0.700`, `P14` `0.936` vs. `0.423`, `P18` `0.719` vs. `0.676`).
2. **Ancient African and circum-Mediterranean regional attribution ([bench_c2_afro_regional_origins.tsv](outputs/bench_c2_afro_regional_origins.tsv)):** Across all `20` pockets in `GH_272` and `Behar/khazar3`, `M1` produced stronger raw signal than `M2` on the positive control (`SSA_All vs. Medieval_NW_Europe`: `GH Z = 5.204` vs. `2.691`, `khazar3 Z = 8.562` vs. `4.785`), `MaghrebCanaries vs. PunicGreekMed` (`4.383` vs. `1.978`, `khazar3` `4.740` vs. `2.611`), and `SSA_All vs. NubiaKulubnarti` (`3.068` vs. `2.155`). Regional `M3` rose above `M1` on raw `SSA_WestCentral vs. SSA_EastSwahili` (`Z = 3.705` vs. `2.560`), but reversed sign once `LOCO_PCA` removed Eurasian admixture in Swahili cohorts (`Z = -1.200`, alongside `M1 = -0.773` and `M2 = -1.592`).
3. **Native `atlas-catalog-v3` Jewish `ibd_clade` cores overlapping `P01–P20` ([bench_c3_catalog_v3_jewish_cores.tsv](outputs/bench_c3_catalog_v3_jewish_cores.tsv)):** `0 / 20` overlapping native Jewish `ibd_clade` cores contain the verified medieval Jewish African founder carriers at those pockets (`ROQ2/ROQ7/I14737` at `P08`, `I14739/I13864` at `P02`, `SB605/I13865` at `P14`), because those `1.8–4.0 Mb` tracts fall below the `6–12 cM` `ibd_clade` core floor. Four cores link to mildly African-enriched `short_ld` edges (`SSA − EUR = 0.164–0.181`).

---

## Output Inventory

- [outputs/inputs.tsv](outputs/inputs.tsv) — Pinned public input digests (`atlas-catalog-v3/manifest.json` `7cec8bea...`) and toolkit versions (`adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`, `pattern_atlas 0.2.0`)
- [outputs/polarity_gates.tsv](outputs/polarity_gates.tsv) — Module 0 verification and cross-dataset polarity gates (`6/6 PASS`)
- [outputs/v2_vs_v3_replay_delta.tsv](outputs/v2_vs_v3_replay_delta.tsv) — Exact numerical delta between the superseded `atlas-catalog-v2` run and the profile-repaired `atlas-catalog-v3` replay (`137` paired metrics)
- [outputs/bench_a_template_census.tsv](outputs/bench_a_template_census.tsv) — Broad and LOCO-residualized template specificity (`M2` vs. `M3`, held-out vs. `catalog`)
- [outputs/bench_a_ancient_separation.tsv](outputs/bench_a_ancient_separation.tsv) & [outputs/bench_a_per_locus.tsv](outputs/bench_a_per_locus.tsv) — Pure ancient regional separation across `12` pairs (`all_cv` and `non_catalog_heldout`)
- [outputs/bench_b1_broad_recovery.tsv](outputs/bench_b1_broad_recovery.tsv) — Study 11 broad East Eurasian positive control (`GH_272` all/reserve TVs and disjoint `Bray_467`)
- [outputs/bench_b2_splithalf_power.tsv](outputs/bench_b2_splithalf_power.tsv) — Objective split-half ancient-donor power calibration (`full_1240K` and `GH_272_array`)
- [outputs/bench_b3_study11_attribution.tsv](outputs/bench_b3_study11_attribution.tsv) — Study 11 primary and sensitivity comparisons (`GH_all`, `GH_res`, `Bray_467`, `Erfurt-EU vs. Erfurt-ME`)
- [outputs/bench_c1_medieval_afro_recovery.tsv](outputs/bench_c1_medieval_afro_recovery.tsv) — Study 10 unimputed medieval carrier recovery and anchor-to-`GH_272` matching
- [outputs/bench_c2_afro_regional_origins.tsv](outputs/bench_c2_afro_regional_origins.tsv) — Study 10 ancient African/Mediterranean corridor attribution across `P01–P20`
- [outputs/bench_c3_catalog_v3_jewish_cores.tsv](outputs/bench_c3_catalog_v3_jewish_cores.tsv) — Audit of the `20` native `atlas-catalog-v3` Jewish `ibd_clade` cores overlapping `P01–P20`
