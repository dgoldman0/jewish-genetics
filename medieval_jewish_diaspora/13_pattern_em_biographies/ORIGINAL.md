> **Archived interpretation from 29 December 2026.** Read the [1 January evidence review](README.md) for the corrected carrier counts, dates, assay definitions and limits on inference. The original text and figure below retain the classifications used in the first run.

# Study 13: Two-Copy EM Pattern Biographies, Time-Sliced Mediterranean Trajectories, Assortment Clocks & Jewish Core Precursors (`13_pattern_em_biographies`)

## Takeaway

Coverage-invariant two-copy EM modeling (`pattern_atlas 0.1.0`), paired with an ascertainment-controlled `AllRare` transversion scan (`65,451` `< 3%` MAF markers) after purging shared East-Eurasian and Paleolithic-Eurasian alleles, sharpens both the timing and demographic mode of North African and Sub-Saharan African ancestry in medieval European Jews (`43` primary burials across Tàrrega, Erfurt, and Norwich). Rather than matching Pre-Roman Punic (`n = 381`), Bronze/Iron Age Levantine (`n = 100`), or post-Roman medieval Italian (`n = 91`) baselines, medieval Jewish Maghrebi-shared (`AFRO_MAGHREB`) and strictly non-Maghrebi West/Central/Southern African (`SSA_WCS_SPEC`) rates align closely with the Mediterranean-wide Roman Imperial to Late Antique step-change (`100 BCE–600 CE`: Imperial Rome, Roman/Medieval Levant, and Roman-to-Early-Medieval Iberia), with `8 / 23` Jewish-carried `AFRO_MAGHREB` clusters absent from pre-Roman West Eurasia and emerging first in Imperial Rome, Roman Austria, and Late Antique Iberia (`170–482 CE`). Two independent recombination clocks—full decay of `1–2.5 cM` mesoscale chain coupling alongside retained `< 0.5 cM` microscale coherence, and consistency with within-stratum cross-chromosome independent assortment (`R_OD = 0.92–1.33`, `p = 0.08–0.63`) against strongly overdispersed Imperial Roman (`R_OD = 3.19–4.23`, `p = 0.001`) and Islamic Iberian (`R_OD = 6.73–7.99`, `p = 0.001`) positive controls—weigh against recent medieval entry and support multi-generation homogenization prior to the `1190–1349 CE` dispersal. Meanwhile, cross-scale precursor tracing across `216 / 278` paired medieval Jewish `ibd_clade` cores places the bulk of shared bottleneck haplotypes on Roman/Late-Antique Aegean–Anatolian, Imperial/Late-Antique Italian, and Levantine templates above both northwestern and eastern European baselines (`p = 0.001–0.041` over `Med_NW_EUR_Null`; `p < 10⁻⁵` over `Eastern_EUR_Med`, even inside `Erfurt_EU` cores), with `Maghreb_Core` present as a reproducible minor layer (`2.58×` over uncarried controls, `p < 10⁻⁶`).

---

![Study 13 four-panel summary](figures/pattern_em_biographies.png)

*Figure 1. (A) Purged `AllRare` minor allele rates ($\pm 95\%$ delete-one-chromosome jackknife CI) across time-sliced Mediterranean cohorts compared against medieval Jewish strata. (B) Call-rate- and assay-adjusted cross-chromosome overdispersion ($R_{\mathrm{OD}}$; `1.0` = independent assortment) across heterogeneous positive controls, calibrated F1–F3 migrant-injection power simulations, and medieval Jewish strata. (C) Two-scale cis-coupling clock (`< 0.5 cM` LOO log-loss gain vs. `1–2.5 cM` chain $\Delta\ell$) on purged African/Maghrebi patterns, with `Gate0c` 50%-masking invariance inset. (D) Paired carried-minus-control `short_ld` precursor contrasts across `198` pure medieval Jewish `ibd_clade` cores relative to `Eastern_EUR_Med` (`†` indicates `p < 0.05` above `Med_NW_EUR_Null`).*

---

## 1. Study Design, Data Provenance & Validation Gates (`Module 0`)

All parameters were pre-registered in [DESIGN.md](DESIGN.md). The pipeline ([run_pattern_em_biographies.py](run_pattern_em_biographies.py)) operates strictly read-only on public releases: the ratified `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`), the `14,478`-row Tàrrega-inclusive 45-panel bundle (`merge_manifest.tsv` SHA-256 `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`), `ENA PRJEB107193` public calls for the `4` Tàrrega burials absent from the bundle (`ROQ1`, `ROQ10`, `ROQ11`, `ROQ15`), and `AADR v66.p1` public calls for `SB696.SG` and the `5` sparse Erfurt burials (`I14848`, `I14849`, `I14854`, `I14899`, `I14900`, logged separately from the `43` primary burials). All `48` medieval Jewish burials and `2` Norwich duplicates (`SB606`, `SB671`) are excluded from EM model fitting (`cat_non_mj`), `LOCO PC1..PC10` fitting (`2,067` non-Jewish reference rows), corridor tag calibration (`Med_NW_EUR_Cal`, `n = 250`), and every reference or time-sliced comparator cohort, keeping all medieval Jewish burials and `Med_NW_EUR_Null` (`n = 250`) strictly out-of-sample.

All five pre-registered gates passed ([outputs/validation_gates.tsv](outputs/validation_gates.tsv), [outputs/inputs.tsv](outputs/inputs.tsv)):

| Gate | Status | Key Observed Metric | Requirement |
| :--- | :--- | :--- | :--- |
| `Gate0a_Atlas_And_Models` | `PASS` | `manifest=91f503e7c065`; `3,131` `RareCluster`s (`1,067` `m >= 3`); `935` chains; `278` Jewish `ibd_clade` cores (`52`/`226` metadata; `51`/`227` supported) | Exact pinned catalog counts |
| `Gate0b_ExtraMedieval_Concordance` | `PASS` | `12 / 12` anchors at `1.000000` homozygote concordance (`11 >= 200k` SNPs, min `103,268`); `0` 2-bit packing roundtrip mismatches | `>= 0.9995` concordance; `0` roundtrip mismatches |
| `Gate0c_CoverageInvariance_MJ43` | `PASS` | `50%` masking on `MJ43`: binary median `0.0000×` (`n = 400`) vs. EM `π` `1.0243×` (`n = 1,228`) and posterior `0.9451×`; `NW_EUR_Null` binary `0.3333×` vs. EM `1.0391×` | Binary `< 0.50×` and EM `π` in `[0.85×, 1.15×]` |
| `Gate0d_CohortDisjointness` | `PASS` | `0` shared `master_id`s; `Maghreb_Core=47`; `Italy` `228/87/30/56/35`; `Iberia` `58/168/118/55`; `AegeanAnat` `41/22/69`; `Levant` `100/29` | Zero overlap; minimum time-slice sizes |
| `Gate0e_AllRare_Parity` | `PASS` | `65,451` reference-eligible `< 3%` MAF transversions across `22` autosomes | Exact `65,451` parity |

---

## 2. Module 1: Coverage-Invariant EM Recovery, Basal-Allele Purge & Time-Sliced Mediterranean Curves

### 2.1 Purging Shared East-Eurasian and Paleolithic-Eurasian Alleles
An initial diagnostic showed that classifying African corridors solely against West Eurasian references admitted `209 / 275` `AFRO_MAGHREB` and `343 / 408` `SSA_WCS_SPEC` `RareCluster` haplotypes that also circulate in East Asia, Siberia, the Americas, Oceania, or Paleolithic Eurasia, artificially elevating `Eastern_EUR_Med` (`carpathian_migration` Avars/Magyars) and pulling earliest European carrier dates to `-43,925 BCE`. Adding explicit continental exclusions (`EastEurasia_Americas_Oceania < 0.01`, `n = 3,967`; `Paleo_Meso_NonAfrica < 0.01`, `n = 450`) while leaving downstream Mediterranean recipients (`Punic_Core_Med`, `Italy_PreRoman`) unconstrained yields `66` purged `AFRO_MAGHREB` and `65` purged `SSA_WCS_SPEC` (`70` `SSA_NON_MAGHREB_BROAD`) `RareCluster` haplotypes alongside `1,741` `AFRO_MAGHREB`, `7,812` `SSA_WCS_SPEC`, and `53` `MAGHREB_SPEC` `AllRare` transversions. After purging, `Eastern_EUR_Med` (`n = 2,020`) drops to the northwestern European null (`AllRare` `AFRO_MAGHREB` `0.00096` vs. `Med_NW_EUR_Null` `0.00127`; `SSA_WCS_SPEC` `0.00070` vs. `0.00065`), and cross-cohort concordance between `RareCluster EM` and `AllRare` reaches Spearman `r = 0.940` (`AFRO_MAGHREB`) and `r = 0.824` (`SSA_WCS_SPEC`). No `< 3%` MAF `RareCluster` survives strict `MAGHREB_SPEC` purging (`0` clusters vs. `53` `AllRare` transversions), defining an explicit coverage boundary for `atlas-catalog` rare pairs.

### 2.2 Capture-vs.-Shotgun Rescue (`Exp 1A`)
Exact two-copy EM removes the `.SG`-vs.-`.AG/.TW` detection skew observed in [Study 12](../12_maghrebi_african_corridors/README.md) ([outputs/exp1a_em_vs_binary_recovery.tsv](outputs/exp1a_em_vs_binary_recovery.tsv)):
- On purged `AFRO_MAGHREB` (`66` clusters), capture-only `Medieval_Jewish_AG_TW_36` recovers `4.00×` more `P >= 0.50` hits than binary scanning (`8` vs. `2`; `3.33×` on `All43`, `10` vs. `3`) and reaches `π_EM = 0.01111` (`7.08×` `Med_NW_EUR_Null` `0.00157`, Mann–Whitney `p = 0.0036`, `LOCO PC1..PC10 + assay + coverage` residualized `p = 0.0245`), matching `All43` (`π_EM = 0.01061`, `6.76×`, residualized `p = 0.0233`).
- On purged `SSA_WCS_SPEC` (`65` clusters), `AG_TW_36` recovers `4.00×` more `P >= 0.50` hits than binary (`8` vs. `2`; `7.00×` on `Erfurt_AG_TW_25`, `7` vs. `1`), with near-identical `π_EM` across `AG_TW_36` (`0.00799`) and `All43` (`0.00860`, `3.45×` `Med_NW_EUR_Null` `0.00249`).
- `AllRare` transversion rates mirror this assay invariance (`AFRO_MAGHREB`: `AG_TW_36` `0.00662 ± 0.00049` vs. `SG_7` `0.00673 ± 0.00079`; `SSA_WCS_SPEC`: `AG_TW_36` `0.00282 ± 0.00020` vs. `SG_7` `0.00339 ± 0.00025`).

### 2.3 Time-Sliced Mediterranean Trajectories (`Exp 1A + 1B`)
Full trajectories across `33` cohorts appear in [outputs/exp1a_mediterranean_time_slices.tsv](outputs/exp1a_mediterranean_time_slices.tsv) and [outputs/exp1b_allrare_control.tsv](outputs/exp1b_allrare_control.tsv); per-burial profiles for all `48` medieval Jewish burials are in [outputs/exp1a_individual_em_profile.tsv](outputs/exp1a_individual_em_profile.tsv):

| Cohort (`n`) | `AFRO_MAGHREB` EM $\pi$ (`66` haps) | `AFRO_MAGHREB` `AllRare` (`1,741` TVs) | `SSA_WCS_SPEC` EM $\pi$ (`65` haps) | `SSA_WCS_SPEC` `AllRare` (`7,812` TVs) | `MAGHREB_SPEC` `AllRare` (`53` TVs) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `Medieval_Jewish_All43` (`43`) | `0.01061` | `0.00617 ± 0.00043` | `0.00860` | `0.00277 ± 0.00018` | `0.00595 ± 0.00225` |
| `Medieval_Jewish_AG_TW_36` (`36`) | `0.01111` | `0.00662 ± 0.00049` | `0.00799` | `0.00282 ± 0.00020` | `0.00461 ± 0.00241` |
| `Erfurt_ME` (`13`) | `0.01046` | `0.00803 ± 0.00091` | `0.00986` | `0.00299 ± 0.00026` | `0.00526 ± 0.00274` |
| `Erfurt_EU` (`12`) | `0.01239` | `0.00377 ± 0.00063` | `0.00630` | `0.00182 ± 0.00019` | `0.00473 ± 0.00393` |
| `Tarrega_All11` (`11`) | `0.01839` | `0.00763 ± 0.00100` | `0.00776` | `0.00392 ± 0.00048` | `0.00481 ± 0.00586` |
| `Norwich_4` (`4`) | `0.01727` | `0.00672 ± 0.00140` | `0.02091` | `0.00341 ± 0.00051` | `0.01290 ± 0.00939` |
| `Italy_PreRoman` (`228`) | `0.00604` | `0.00336 ± 0.00018` | `0.00630` | `0.00170 ± 0.00005` | `0.00566 ± 0.00137` |
| `Italy_Imperial` (`87`) | `0.00756` | `0.00538 ± 0.00015` | `0.00594` | `0.00249 ± 0.00012` | `0.00697 ± 0.00169` |
| `Italy_LateAnt` (`30`) | `0.00895` | `0.00324 ± 0.00030` | `0.00847` | `0.00184 ± 0.00012` | `0.00191 ± 0.00150` |
| `Italy_EarlyMed` / `HighLateMed` (`56`/`35`) | `0.00889` / `0.00439` | `0.00285` / `0.00299` | `0.00518` / `0.00595` | `0.00145` / `0.00160` | `0.00422` / `0.00411` |
| `Iberia_PreRoman` (`58`) | `0.00818` | `0.00359 ± 0.00028` | `0.00625` | `0.00186 ± 0.00010` | `0.00337 ± 0.00173` |
| `Iberia_Rom_LateAnt` (`168`) | `0.01484` | `0.01086 ± 0.00045` | `0.00988` | `0.00501 ± 0.00015` | `0.01716 ± 0.00391` |
| `Iberia_EarlyMed` (`118`) | `0.00969` | `0.00700 ± 0.00037` | `0.00816` | `0.00327 ± 0.00016` | `0.00783 ± 0.00228` |
| `Iberia_Islamic_HighMed` (`55`) | `0.01577` | `0.00936 ± 0.00051` | `0.01238` | `0.00535 ± 0.00028` | `0.00675 ± 0.00248` |
| `Levant_BA_IA` (`100`) | `0.00100` | `0.00000` (excl.) | `0.00094` | `0.00000` (excl.) | `0.00000` (excl.) |
| `Levant_Rom_Med` (`29`) | `0.01044` | `0.00625 ± 0.00054` | `0.00682` | `0.00340 ± 0.00018` | `0.00705 ± 0.00289` |
| `AegeanAnat_PreRoman` / `Rom_LA` (`41`/`22`) | `0.00399` / `0.00809` | `0.00179` / `0.00389` | `0.00620` / `0.00989` | `0.00093` / `0.00187` | `0.00451` / `0.00703` |
| `Punic_Core_Med` (`381`) | `0.00521` | `0.00277 ± 0.00011` | `0.00517` | `0.00142 ± 0.00003` | `0.00425 ± 0.00075` |
| `Med_NW_EUR_Null` (`250`) | `0.00157` | `0.00127 ± 0.00008` | `0.00249` | `0.00065 ± 0.00003` | `0.00217 ± 0.00050` |
| `Eastern_EUR_Med` (`2,020`) | `0.00224` | `0.00096 ± 0.00004` | `0.00293` | `0.00070 ± 0.00002` | `0.00176 ± 0.00044` |

Every Mediterranean region exhibits a sharp Roman Imperial to Late Antique step-change (`Italy_PreRoman` $\rightarrow$ `Italy_Imperial`: `+60%` `AFRO_MAGHREB`, `+47%` `SSA_WCS_SPEC`; `Iberia_PreRoman` $\rightarrow$ `Iberia_Rom_LateAnt`: `+202%` / `+170%`; `AegeanAnat_PreRoman` $\rightarrow$ `Rom_LateAnt`: `+118%` / `+101%`; `Levant_BA_IA` $\rightarrow$ `Levant_Rom_Med`: `0` $\rightarrow$ `0.00625` / `0.00340`), followed in Italy by a post-Roman retreat (`Italy_EarlyMed` / `HighLateMed` drop back to `0.00285–0.00299` and `0.00145–0.00160`). `Erfurt_ME`, `Tarrega_All11`, and `Norwich_4` sit statistically indistinguishable from one another at `2.0×–2.9×` above `Punic_Core_Med`, `Italy_PreRoman`, and post-Roman medieval Italy, aligning with the Imperial Roman / Roman-Levantine / Early Medieval Iberian plateau, while `Erfurt_EU` scales downward (`0.00377` / `0.00182`) in proportion to its ~`35–40%` Eastern European ancestry. Unsupervised outlier discovery ([outputs/exp1c_unsupervised_outliers.tsv](outputs/exp1c_unsupervised_outliers.tsv)) independently surfaces `50` non-NW-European patterns in `MJ43` (`49` `m >= 3` clusters, `1` `local_combination`), spanning both African/Maghrebi haplotypes (`rcl_4bc3c3b8cf74b152:h1`, `7` carriers across Norwich, Erfurt, and Tàrrega; `rcl_0e0444253ba911e0:h1`, `Maghreb_Core 0.409` + `roman_iberia`) and East-Eurasian/Carpathian haplotypes (notably in `Erfurt_EU` and `I14852`).

---

## 3. Module 2: Chronological Arrival Biographies & Two-Scale Cis-Coupling Clock

### 3.1 Two-Stratum Arrival Biographies (`Exp 2A`)
Tracing all `23` Jewish-carried purged `AFRO_MAGHREB` and `15` `SSA_NON_MAGHREB_BROAD` clusters across the `8` non-Jewish West Eurasian archaeological eras ([outputs/exp2a_jewish_pattern_biographies.tsv](outputs/exp2a_jewish_pattern_biographies.tsv), [outputs/exp2a_biography_summary.tsv](outputs/exp2a_biography_summary.tsv)) resolves two chronological strata:
1. **Roman Imperial to Early Medieval horizon-emergent arrivals (`8 / 23` `AFRO_MAGHREB`, `2 / 15` `SSA_NON_MAGHREB_BROAD`):** Absent (`0.00000`) across Paleolithic, Neolithic, Bronze, and Iron Age West Eurasia, with positive `LOCO PC1..PC10 + assay + coverage`-adjusted temporal slopes (`t_adj = +2.47` to `+4.83`, BH-FDR `q = 3.6×10⁻⁵` to `0.072`). Their earliest confident non-Jewish European carriers appear in Imperial Rome (`R11120`, `200 CE`, `rcl_50c0628a046dd3f7:h1`), Roman Italy (`I21850`, `-46 BCE`, `rcl_fb76da885322afbf:h1`, `t_adj = +4.34`, `q = 0.00028`), Roman Austria (`R10667`, `170 CE`, `rcl_ef067c84d997270b:h1`, `q = 0.020`), and Late Antique to Early Medieval Iberia (`I37253` `450 CE`, `I35944` `450 CE`, `I3576` `482 CE`, `I3585` `755 CE`), including `rcl_5a8dbeef2c50caaa:h1` inside `S10` pocket `P06` (`chr1:173.5 Mb`, `t_adj = +4.83`, `q = 3.6×10⁻⁵`).
2. **Pre-Roman Neolithic Mediterranean persisters (`15 / 23` `AFRO_MAGHREB`, `13 / 15` `SSA_NON_MAGHREB_BROAD`):** Already present in Neolithic Europe (`-5850` to `-4600 BCE`) with flat or declining temporal slopes (e.g., `rcl_2ba431ef2cdca7ec:h1`, `t_adj = -4.30`, `q = 0.00033`), reflecting deeper circum-Mediterranean Neolithic gene flow retained across southern Europe.

### 3.2 Two-Scale Cis-Coupling Decay (`Exp 2B`)
Comparing `1–2.5 cM` `local_combination` chain coupling (`mean_dll`) against `< 0.5 cM` `RareCluster` leave-one-marker-out predictive gain ([outputs/exp2b_cis_coupling_clock.tsv](outputs/exp2b_cis_coupling_clock.tsv)) separates intact source haplotypes from recombined Mediterranean recipient tracts. On purged African/Maghrebi patterns (`136` clusters, `4` chains), `SSA_WCS` maintains strong coupling at both scales (`micro ll_rel_gain = +0.4560`, `other1 = 0.581`; `meso mean_dll = +0.2861 ± 0.0529`). Across `Medieval_Jewish_All43` (`micro = +0.1623`, `other1 = 0.297`; `meso = -0.0065 ± 0.0048`) and capture-only `AG_TW_36` (`micro = +0.1628`, `other1 = 0.324`; `meso = -0.0067 ± 0.0063`), `< 0.5 cM` rare-cluster coherence persists at levels matching `Italy_Imperial` (`+0.244`), `Iberia_Rom_LateAnt` (`+0.188`), and `Levant_Rom_Med` (`+0.226`), whereas `1–2.5 cM` mesoscale chain coupling has fully decayed (`~0`), contrasting with the negative microscale score in `Levant_BA_IA` (`-0.0508`, `other1 = 0.023`). On genome-wide `all_patterns` (`935` chains), `Medieval_Jewish_All43` retains normal positive mesoscale coupling (`+0.0142 ± 0.0013`), indicating that the zero mesoscale signal on African chains is specific to decayed African tracts rather than a coverage artifact.

---

## 4. Module 3: Jewish `ibd_clade` Core Precursors & Cross-Chromosome Assortment Clock

### 4.1 Cross-Scale Precursor Tracing Across `278` Jewish `ibd_clade` Cores (`Exp 3A`)
All `278` `grch37_jewish_imputed` `ibd_clade` cores overlap `2–24` `short_ld` windows (median `12.0`), yielding `216 / 278` paired cores (`198` `Pure_MJ_Cores` excluding the `5` non-Jewish IBD connectors `R32`, `R51`, `I12991`, `I33809`, `I33893`; `46` `Multi_ge3`; `78` `Erfurt_ME`; `66` `Erfurt_EU`; `24` `Tarrega`; `70` `Norwich`; `55` `Cross_Site`), alongside `16 / 278` cores paired on nested `< 3%` MAF `RareCluster`s ([outputs/exp3a_jewish_ibd_core_precursors.tsv](outputs/exp3a_jewish_ibd_core_precursors.tsv), [outputs/exp3a_jewish_core_regional_contrasts.tsv](outputs/exp3a_jewish_core_regional_contrasts.tsv), [outputs/exp3a_jewish_core_examples.tsv](outputs/exp3a_jewish_core_examples.tsv)):
- **Dominant Eastern/Central Mediterranean founder core (`short_ld`, `n = 198` `Pure_MJ_Cores`):** Contrasting paired `(carried - control)` enrichment directly against `Med_NW_EUR_Null` and `Eastern_EUR_Med` places the highest excess on Roman/Late-Antique and Byzantine Aegean–Anatolia (`AegeanAnat_Rom_LateAnt` `conf_dod = +0.0139`, `p = 0.0027` above `NW_EUR`; `All_278` `meanp_dod = +0.0078`, `p = 0.0242`; `AegeanAnat_Byz_Med` `conf_dod = +0.0098`, `p = 0.00036`), Imperial and Late-Antique/Medieval Italy (`Italy_Imperial` `conf_dod = +0.0054`, `p = 0.0157` above `NW_EUR`; `Italy_LateAnt_Med` `meanp_dod = +0.0039`, `p = 0.0407`), and Roman/Bronze-Iron-Age Levant. Every Eastern and Central Mediterranean cohort strongly exceeds `Eastern_EUR_Med` (`p < 10⁻⁵` on `Pure_MJ_Cores`), and this Mediterranean dominance persists even inside pure `Erfurt_EU_Cores` (`n = 66`: `Italy_Imperial` `p = 0.00049` over `Eastern_EUR_Med` and `p = 0.0326` / `0.0089` over `NW_EUR`; `AegeanAnat_PreRoman` `p = 0.00038`; `Levant_BA_IA` `p = 0.0117`), showing that shared bottleneck IBD segments preferentially capture the pre-dispersal Mediterranean Jewish core.
- **Minor Maghrebi and isolated African tracts inside Jewish cores:** Inside `Pure_MJ_Cores`, `Maghreb_Core` retains reproducible `2.58×` enrichment of core-carried `short_ld` templates over matched uncarried overlapping controls (`129 / 2 / 67`, `p < 10⁻⁶`, replicating across all `6` strata/tiers: `Erfurt_ME` `p = 0.00034`, `Erfurt_EU` `p = 0.00002`, `Tarrega` `p = 0.042`, `Norwich` `p = 0.00019`, `Cross_Site` `p = 0.016`), though at lower absolute affinity than West Eurasian regions (`-0.0335` vs. `NW_EUR`), while `SSA_All` shows no core-wide confident enrichment (`1.18×`, `p = 0.392`). At the rarer `< 3%` MAF `RareCluster` scale (`16` paired cores), core-carried clusters show highest excess in `Levant_BA_IA` (`meanp_ratio = 1.78×`, `p = 0.029`), `Pre1000_Levant_AegeanAnat` (`p = 0.0155`), and `Italy_Imperial` (`conf_ratio = 3.12×`, `meanp p = 0.0386`; `Pure_MJ` `3.36×`, `p = 0.0479`), alongside specific worked Afro-Maghrebi/SSA tracts shared inside the IBD network—including `vtx_b7da469fc780a718` (`chr4:154–164 cM`, Norwich `SB604+SB676`, `8`-marker cluster `P = 0.999` peaking in `Maghreb_Core 12.8%` and `SSA_All 11.3%`), `vtx_43f7467b0c694649` (`chr2:246–256 cM`, `Erfurt_ME` `I14741+I14851`, `4`-marker cluster), and `vtx_997964acfdec66e9` (`chr3:124–134 cM`, `3`-person `Erfurt_EU` core carrying a `SSA_WCS_SPEC` cluster).

### 4.2 Within-Stratum Cross-Chromosome Independent-Assortment Clock (`Exp 3B`)
Under recent admixture, individuals inheriting elevated African or Maghrebi ancestry carry excess corridor alleles simultaneously across multiple unlinked chromosomes, driving call-rate- and assay-adjusted overdispersion $R_{\mathrm{OD}} > 1$ against `1,000` within-stratum chromosome permutations (`N1b`). Full results and F1–F3 synthetic migrant-injection power calibrations appear in [outputs/exp3b_cross_chrom_assortment.tsv](outputs/exp3b_cross_chrom_assortment.tsv):

| Stratum / Benchmark (`n`) | `AFRO_MAGHREB` $R_{\mathrm{OD}}$ (`p` / power) | `SSA_WCS_SPEC` $R_{\mathrm{OD}}$ (`p` / power) | `MAGHREB_SPEC` $R_{\mathrm{OD}}$ (`p` / power) |
| :--- | ---: | ---: | ---: |
| `Iberia_Islamic_HighMed` (`55`, pos. ctrl) | `6.73` (`p = 0.001`) | `7.99` (`p = 0.001`) | `1.24` (`p = 0.088`) |
| `Punic_oAfrica` (`14`, pos. ctrl) | `6.46` (`p = 0.001`) | `8.28` (`p = 0.001`) | `1.20` (`p = 0.253`) |
| `Italy_Imperial` (`87`, pos. ctrl) | `3.19` (`p = 0.001`) | `4.23` (`p = 0.001`) | `1.42` (`p = 0.009`) |
| `Sim: All43 + 15% F1 (q = 50%)` | `4.05` (`50 / 50`) | `9.12` (`50 / 50`) | `2.34` (`44 / 50`) |
| `Sim: All43 + 15% F2 (q = 25%)` | `2.00` (`40 / 50`) | `4.47` (`50 / 50`) | `1.19` (`19 / 50`) |
| `Sim: All43 + 25% F3 (q = 12.5%)` | `1.41` (`25 / 50`) | `2.37` (`50 / 50`) | `0.95` (`9 / 50`) |
| `WithinStratum_HC34` (`34`, `>= 1,500` calls) | `1.33` (`p = 0.084`) | `0.98` (`p = 0.514`) | `0.92` (`p = 0.626`) |
| `Erfurt_HighCov24` (`24`) | `1.15` (`p = 0.259`) | `1.43` (`p = 0.069`) | `0.95` (`p = 0.540`) |
| `Tarrega_HighCov7` (`7`) | `2.40` (`p = 0.026`) | `0.71` (`p = 0.664`) | `0.99` (`p = 0.707`) |
| `MJ_All43` (`RareCluster EM`, `43`) | `0.94` (`p = 0.553`) | `0.69` (`p = 0.956`) | — |
| `Med_NW_EUR_Null` (`250`, neg. ctrl) | `0.96` (`p = 0.662`) | `1.05` (`p = 0.256`) | `0.95` (`p = 0.713`) |

On unweighted `All43` / `Tarrega_All11` `AllRare` rates, sparse-call noise in two low-coverage Tàrrega burials (`ROQ15`, `7/589`, and `ROQ10`, `0/423`) plus between-stratum differences (`Erfurt_EU` diluted relative to `Erfurt_ME`, Norwich, and Tàrrega) initially produced `R_OD = 1.66–2.09` on `SSA_WCS_SPEC`. Restricting to the `34` high-coverage burials (`>= 1,500` `SSA_WCS_SPEC` calls) and removing between-stratum means (`WithinStratum_HC34`) brings `SSA_WCS_SPEC` (`R_OD = 0.98`, `p = 0.514`; `Tarrega_HighCov7` `R_OD = 0.71`, `p = 0.664`) and `MAGHREB_SPEC` (`R_OD = 0.92`, `p = 0.626`) into agreement with independent assortment despite `50 / 50` calibrated detection replicates for `15–25%` F1–F3 admixture. `AFRO_MAGHREB` is similarly consistent with independent assortment in `Erfurt_HighCov24` (`1.15`, `p = 0.259`), `WithinStratum_HC34` (`1.33`, `p = 0.084`), and `RareCluster EM` (`0.94`, `p = 0.553`), while `Tarrega_HighCov7` shows a mild nominal within-cemetery spread (`R_OD = 2.40`, `p = 0.026`, driven by higher rates in `ROQ5` `1.73%` and `ROQ3` `1.17%` versus `ROQ13` `0.38%` and `ROQ2` `0.43%`, absent on `SSA_WCS_SPEC` and `MAGHREB_SPEC`), compatible with modest Iberian-tail substructure inside Tàrrega alongside an already homogenized pan-European Jewish baseline.

---

## 5. Hypothesis Evaluation, Archive Gaps & Negative-Evidence Bounds

Taken together, the three modules weigh against `H0` (coverage/ascertainment artifact), `H1` (pure Bronze/Iron Age Levantine or Pre-Roman Punic retention), and `H3` (recent medieval pulse within `1–3` generations of `1190–1349 CE`), and **favor `H4` (stratified multi-layer Mediterranean history anchored on `H2`)**: a dominant Roman/Late-Antique Eastern-Mediterranean and Italian founder core carrying a minor (~single-digit-percent) Maghrebi and non-Maghrebi Sub-Saharan African layer that matches the Roman Imperial to Late Antique Mediterranean step-change and had already recombined and assorted independently across chromosomes prior to the `1190–1349 CE` dispersal.

Explicit coverage and identifiability limits remain:
1. **Unmeasured ancient corridors:** Public `AADR v66.p1` and bundle `8baa81f0...` contain `0` ancient Maghrebi genomes after `152 CE`, `0` post-`100 BCE` high-coverage Egyptian genomes, and `0` Early Medieval Sicilian genomes. Roman-to-medieval North African and Sicilian Jewish/host intermediaries are therefore constrained indirectly through Imperial Rome, Roman-to-Islamic Iberia, and Roman/Medieval Levant rather than direct medieval Maghrebi/Sicilian samples.
2. **Power bounds on distant/low-pulse admixture:** While `Exp 3B` detects `40/50–50/50` replicates for `15%` F1–F2 and `25/50–50/50` replicates for `25%` F3 recent admixture on `AFRO_MAGHREB` and `SSA_WCS_SPEC`, very small single-individual F3+ pulses (`< 5%` ancestry in `1–2` burials) or multi-century Late Antique/Early Medieval pulses (`> 10` generations before `1190–1349 CE`) fall below the cross-chromosome assortment horizon and are not excluded.
3. **Catalog scope:** Purging shared East-Eurasian/Paleolithic alleles leaves `0` strictly `MAGHREB_SPEC` `< 3%` MAF `RareCluster`s in `atlas-catalog` (`53` `AllRare` TVs carry that contrast), and `62 / 278` Jewish `ibd_clade` cores had zero carried `short_ld` templates at `mean P >= 0.35`, which reflects template thresholds rather than negative ancestry evidence.

---

## 6. Reproducibility & Offline Verification

```bash
python3 medieval_jewish_diaspora/13_pattern_em_biographies/make_figure.py
python3 medieval_jewish_diaspora/13_pattern_em_biographies/verify.py
```

All outputs live under [outputs/](outputs/) (`15` TSV files) and [figures/](figures/) (`pattern_em_biographies.{png,pdf}`).
