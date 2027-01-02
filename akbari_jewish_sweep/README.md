# Medieval Jewish Cohort Sweep Against the Akbari 2026 Capture Atlas and Southeastern Macro-Region

Comparing medieval European Jewish genomes against the newly released ancient capture archive separated family kinship from deeper population ties: the scan found no close relatives or long shared family segments across eras, yet population-level allele comparisons surfaced three meaningful finds. First, once comparisons adjust for an ancient Near Eastern statistical distortion, the previously selected southeastern seed group stands out near the very top of the entire archive in shared ancestry with medieval European Jews. Second, unbiased clustering shows that this seed group is only a slice of a wider southeastern population—leaving out dozens of genetically matching burials, including women from the same and adjacent periods, alongside slightly later Roman-era southeastern groups whose affinity matches or exceeds the seed group. Third, one post-medieval southeastern man stood apart from the whole archive: he carries a classic Ashkenazi maternal founder lineage and shares specific community-level genetic drift with Middle Eastern-shifted medieval Erfurt and Norwich burials, pointing to shared membership in a related founder population rather than a close family tie. Together, these findings flag both that post-medieval man and the omitted southeastern peers for diploid follow-up.

---

## 1. Study Scope, Realized Denominators, and Prior-Evidence Audit

This study implements the pre-registered design in [`DESIGN.md`](DESIGN.md) on the Akbari et al. (2026) `1240K` capture cohort (`PRJEB106907`, `n = 9,426` assays; `55` cross-atlas identity-held assays separated from `9,371` non-held assays; `56` non-UDG rows flagged `tv_only_guard = 1`) and its southeastern macro-region (`region == "SE"`, `n = 2,454`; `4` identity-held separated from `2,450` non-held; `16` `tv_only_guard = 1`). All input accessions, byte sizes, and verified SHA-256 digests are recorded in [`outputs/inputs.tsv`](outputs/inputs.tsv). Verified toolkit versions (`adaptive_kinship 0.6.0`, `genetic_kinship 0.2.7`, `genetic_network 0.10.0`) matched the intake environment. On the `1,243,531`-SNP GRCh37 `2M` grid, `711,567` of `711,580` matched capture sites carried at least one observed Akbari call (`139,188` transversions), yielding `704,968` active autosomal markers (`137,825` transversions) after standard `chr6:25–35 Mb` and `chr8:7–13 Mb` exclusions. Control polarity checks agreed at `100.000%` on `ROQ4` (`1,028,957/1,028,957`), `ROQ7` (`411,160/411,160`), and `I13864.AG` (`665,755/665,755` between `2M.geno.zst` and bundle `8baa81f0...`). Realized kin-free reference bases contained `7,965` unrelated, damage-clean, non-held Akbari profiles in Sweep 1 and `2,169` in Sweep 2 (`SE`-local).

### Prior-Evidence Audit (`akbari_1240k/screen/outputs/`)

Before scoring any fresh model, [`scripts/01_audit_prior_screens.py`](scripts/01_audit_prior_screens.py) audited all published lead and validation tables in `akbari_1240k/screen/outputs/` alongside the read-only score matrices in `akbari_1240k/screen/work/{first,common,native}` ([`outputs/prior_akbari_screen_audit.tsv`](outputs/prior_akbari_screen_audit.tsv), [`outputs/prior_akbari_jewish_panel_leads.tsv`](outputs/prior_akbari_jewish_panel_leads.tsv), [`outputs/prior_akbari_wave1_leads.tsv`](outputs/prior_akbari_wave1_leads.tsv), [`outputs/prior_screen_subthreshold_tail.tsv`](outputs/prior_screen_subthreshold_tail.tsv)):

| Prior screen file | Total rows | `jewish` source-panel (`376`) hits | `jewish` owned (`88`) hits | Erfurt / Tàrrega / Norwich (`38`) hits | Wave-1 (`27`) internal Akbari hits | Wave-1 (`27`) historical hits |
|---|---:|---:|---:|---:|---:|---:|
| `joint_leads.tsv` | 17,554 | 15 | 0 | 0 | 0 | 1 |
| `common_leads.tsv` | 7,169 | 0 | 0 | 0 | 0 | 0 |
| `native_leads.tsv` | 7,114 | 0 | 0 | 0 | 0 | 0 |
| `historical.tsv` | 32 | 0 | 0 | 0 | 0 | 0 |
| `recovered.tsv` | 46 | 0 | 0 | 0 | 0 | 0 |
| `validation.tsv` | 188 | 2 | 0 | 0 | 0 | 1 |

- **Medieval Jewish profiles (`0` prior primary leads):** All `15` `joint_leads.tsv` rows touching the `376` profiles carrying `jewish` in `source_panels` involved non-Jewish comparator profiles (`Carthage`, `Pocklington`, `Ovilava`, `Empúries`, `Mödling`, `Monte Bernorio`, `Segizsay`; including one validated first-degree Carthage–`SE` link `I35285.TW <-> akbari4:I46660.TW`). None involved the `88` `jewish`-owned profiles or any of the `38` Erfurt, Tàrrega, or Norwich profiles in bundle `8baa81f0...`. Inspecting the sub-threshold `joint_historical_basis` matrix (`38 × 9,371`) revealed `1,952` pairs with `z_all >= 3.5 & z_tv >= 1.5`, dominated in the top `30` by raw AADR non-UDG Norwich rows (`SB676.SG`, `SB605.SG`, `SB604.SG`) against Twist (`.TW`) captures — underscoring why clean damage-masked Norwich calls (`norwich_3_clean_2m.npz`) and transversion gating are mandatory.
- **Wave-1 (`27` `SE` `2075/2026 BP`) prior leads:** Zero internal Akbari pairs met the prior screen cutoff (`r_all <= 0.975`, `z_all >= 4.5`, `z_tv >= 2.5`) on either the shared `705k` or native `1.14M` map. The sole historical primary lead (`akbari4:I15866.AG.TW <-> syr013.SG`, `r_all = 0.9738`, `z_all = 10.68`, `z_tv = 4.94`) failed Stage-2 validation (`0` four-way intervals; `Genetic Kinship` favored `unrelated` on both all SNPs and transversions). In the sub-threshold `common`/`native` tails (`z_all >= 3.5 & z_tv >= 1.5`), the single highest-scoring Wave-1 pair across all `9,426` assays was internal pair `I15866.AG.TW <-> I22425.AG.TW` (`common`: `r_all = 0.9822`, `z_all = 5.49`, `z_tv = 1.76`; `native`: `r_all = 0.9831`, `z_all = 5.61`, `z_tv = 3.03`).

---

## 2. Kinship Prescreening and Stage-2 Validation (Sweeps 1 & 2)

Both fresh OOF-SVD fits achieved tight background calibration (`|med_z| <= 0.011`; [`outputs/kinship_calibration.tsv`](outputs/kinship_calibration.tsv)): `sweep1_full_akbari` (`9,468` profiles, `7,965` Akbari basis: `all med_z = -0.0108`, `tv med_z = -0.0070`) and `sweep2_se_local` (`2,496` profiles, `2,169` `SE`-local basis: `all med_z = -0.0060`, `tv med_z = -0.0065`). Reconciled denominators and Stage-2 validation outcomes across all five pools ([`outputs/pool_denominators.tsv`](outputs/pool_denominators.tsv), [`outputs/kinship_leads_ranked.tsv`](outputs/kinship_leads_ranked.tsv), [`outputs/stage2_validation_summary.tsv`](outputs/stage2_validation_summary.tsv)):

| Sweep | Pool | Tested total | Held separated | Assessable non-held | TV-guarded assessable | Nominated (`z>=4, z_tv>=2`) | Nominated clean UDG | Stage-2 validated | Stage-2 numerical pass |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `sweep1_full_akbari` | `mj_vs_full_akbari` | 395,892 | 2,310 | 389,422 | 30,259 | 4 | 3 | 25 | 0 |
| `sweep1_full_akbari` | `wave1_vs_nonse_akbari` | 188,244 | 1,377 | 186,867 | 1,080 | 2 | 2 | 5 | 0 |
| `sweep2_se_local` | `mj_vs_se` | 103,068 | 168 | 102,257 | 7,966 | 2 | 1 | 25 | 0 |
| `sweep2_se_local` | `wave1_vs_other_se` | 65,529 | 108 | 65,421 | 432 | 0 | 0 | 20 | 0 |
| `sweep2_se_local` | `wave1_internal` | 351 | 0 | 351 | 0 | 0 | 0 | 5 | 0 |

- **Zero validated close-kin or long-tract segment links (`0/80` Stage-2 passes; `0/80` four-way `>= 8 cM` tracts):** Across `389,422` assessable `MJ × Full Akbari` pairs, `102,257` assessable `SE`-local `MJ × SE` pairs, `65,421` assessable `SE`-local `Wave1 × other SE` pairs, and `186,867` `Wave1 × non-SE` pairs, no pair produced a qualifying `4`-way pseudo-haploid IBD1 tract (`>= 8 cM`) or passed Stage-2 validation.
- **Wave-1 kinship boundary answer:** Switching from the pan-European basis to the `2,169`-person `SE`-local basis uncovered `0/65,421` qualifying external `SE` relatives of any Wave-1 individual (`max z_all = 3.84`), and validating the top `20` sub-threshold `Wave1 × other SE` pairs plus `5` `Wave1 × non-SE` pairs yielded `0/25` four-way tracts and `0/25` non-unrelated transversion `Genetic Kinship` models. Internally among Wave 1 (`351` pairs), `I15867.AG.TW <-> I22433.AG` (both carrying `mt = H14a2`) showed `0` four-way `>= 8 cM` tracts alongside a marginal `pedigree_model` TV sum (`26.5 cM`) and `onlyAB_4` (`22/22` TV LOCO) call; diploid `ancIBD` in `se_2075bp_cohort` will resolve whether this reflects distant fourth-to-sixth degree kinship or shared community endogamy.
- **Standout population-drift signal in `mj_vs_full_akbari` and `mj_vs_se` (`akbari4:I34375.TW`):** The `#1` ranked cross-era pair in both Sweep 1 (`z_all = 5.105`, `z_tv = 2.432`, `r_all = 0.9830`) and Sweep 2 (`z_all = 5.007`, `z_tv = 2.548`, `r_all = 0.9830`) connected `I14903.AG` (`Erfurt_ME_core`) to `akbari4:I34375.TW` (`SE`, `mean_bp = 396`, `M`, `10.99×`, `mt = K1a9`). Four further `Erfurt_ME_core` individuals (`I13870.AG`, `I14736.AG`, `I14851.AG`, `I13867.AG`) also ranked in the top `10` of `mj_vs_se` against the same `akbari4:I34375.TW` profile (`r_all = 0.9788–0.9891`), while Stage-2 returned `0` four-way `>= 8 cM` tracts (`genome_sub_median = 1.025–1.038`), pointing to shared founder-population drift rather than 1st–4th degree kinship (detailed in Section 3.3).

---

## 3. Sweep 1: Full-Atlas Affinity Ranking (`n = 9,426`) and `akbari4:I34375.TW`

![Sweep 1 full Akbari affinity and specificity](figures/fig1_full_akbari_sweep_and_i34375.png)

### 3.1 Outgroup-$f_3$ Basal-Eurasian Contrast vs. Drift-Free Specificity $f_4$

Evaluating exact `5 cM` block-jackknife statistics on the `30` reference populations ([`outputs/reference_anchor_fstats.tsv`](outputs/reference_anchor_fstats.tsv)) showed a sharp methodological contrast:
- **Raw outgroup-$f_3(\text{Mbuti}; \text{Erfurt\_ME\_core}, X)$ (TV)** is depressed by Basal Eurasian ancestry in Levantine and Egyptian genomes (`Egypt_Ancient_AG = 0.05891`, `Palestinian_DG = 0.05923`, `Wave1_SE_27 = 0.06129`, `Levant_MLBA = 0.06134`) and maximized by low-Basal European/Aegean farmers (`Italy_IA_Etruscan = 0.06375`, `Greece_LBA = 0.06363`). Consequently, raw `f3M_ErfME_tv` places `Wave1_SE_27` at median rank `8,250 / 9,371` among Akbari captures — matching ancient Levantine anchors rather than indicating low Levantine affinity.
- **Drift-free specificity $f_4(\text{MJ\_stratum}, \text{Europe\_Medieval\_Ref}; X, \text{Han\_DG})$** (and Southern-Europe-controlled $f_4(\text{MJ\_stratum}, \text{Italy\_IA\_Etruscan}; X, \text{Han\_DG})$) pairs target $X$ with outgroup `Han_DG` so $X$-specific drift cancels exactly. On `spH_ErfME_Eur_tv`, Levantine and Eastern Mediterranean anchors occupy the top of the scale (`BedouinB_DG = +0.00135`, `Israel_IA12_AG = +0.00114`, `Jordan_LBA = +0.00113`, `Lebanon_Roman_Byz_SG = +0.00112`, `Levant_MLBA = +0.00104`, `Wave1_SE_27 = +0.00099`), ahead of `Anatolia_Byz` (`+0.00079`), `Greece_LBA` (`+0.00050`), and `Italy_IA_Etruscan` (`-0.00016`).

### 3.2 Full-Atlas Placement of Wave 1 and Top `region × era` / `region × date` Clusters

Across all `9,371` non-held Akbari captures ([`outputs/sweep1_full_region_date_summary.tsv`](outputs/sweep1_full_region_date_summary.tsv), [`outputs/sweep1_top_individuals_and_wave1.tsv`](outputs/sweep1_top_individuals_and_wave1.tsv)):
- **Wave-1 (`n = 27`) full-atlas placement:** Median rank **`90 / 9,371`** (`99.0th` percentile; range `2–565`; `15/27` in the top `100`, `24/27` in the top `250`) on `spH_ErfME_Eur_all`; **`183 / 9,371`** (`98.0th` percentile; range `13–876`) on `spH_ErfME_Eur_tv`; **`98 / 9,371`** (`99.0th` percentile) on `Italy_IA`-controlled `spH_ErfME_ItaIA_all`. Among the top `100` individuals across all `9,371` non-held Akbari assays on `spH_ErfME_Eur_all`, `73` come from `SE`, `23` from `SW` (primarily Roman Imperial and Early Medieval `1200 BP` Maghrebi/Mediterranean-shifted profiles such as `I45388.TW` `mt=L2a1+143` and `I30843.TW`), `3` from `C`, and `1` from `E`.
- **Top `region × era` and `region × exact_mean_bp` pools (TV specificity):**

| Pool (`region × era` or `exact_bp`) | `n` (`W1`, `F`/`M`) | `spH_ErfME_Eur_tv` (`Z`) | `spH_ErfME_ItaIA_tv` (`Z`) | `spH_TarW_Eur_tv` (`Z`) | `spH_NorClean_Eur_tv` (`Z`) | `spH_ErfEU_Eur_tv` (`Z`) |
|---|---:|---:|---:|---:|---:|---:|
| `WAVE1_SE_2075_2026BP` | 27 (`27`, `2/25`) | `+0.000985` (`+5.73`) | `-0.000253` (`-1.60`) | `+0.000979` (`+4.04`) | `+0.001396` (`+6.34`) | `-0.000024` (`-0.14`) |
| `SE \| Classical_Hellenistic (1951–2500 BP)` | 113 (`27`, `35/78`) | `+0.000453` (`+2.91`) | `-0.000769` (`-5.32`) | `+0.000349` (`+1.66`) | `+0.000735` (`+3.93`) | `-0.000339` (`-2.20`) |
| `SW \| Roman_Imperial (1551–1950 BP)` | 273 (`0`, `111/162`) | `+0.000411` (`+2.63`) | `-0.000828` (`-5.69`) | `+0.000125` (`+0.59`) | `+0.000597` (`+3.17`) | `-0.000492` (`-3.16`) |
| `SE \| IronAge (2501–3200 BP)` | 145 (`0`, `59/86`) | `+0.000306` (`+1.98`) | `-0.000730` (`-5.05`) | `+0.000008` (`+0.04`) | `+0.000554` (`+2.96`) | `-0.000497` (`-3.19`) |
| `SE \| BP=1965` (`I6855/I6858/I6863`) | 3 (`0`, `2/1`) | `+0.001047` (`+3.87`) | `-0.000030` (`-0.12`) | `+0.000979` (`+2.85`) | `+0.001380` (`+4.46`) | `+0.000090` (`+0.34`) |
| `SE \| BP=2625` | 5 (`0`, `3/2`) | `+0.000979` (`+4.36`) | `-0.000273` (`-1.33`) | `+0.000519` (`+1.77`) | `+0.000931` (`+3.55`) | `-0.000012` (`-0.05`) |
| `SE \| BP=2075` (Wave-1 core) | 25 (`25`, `1/24`) | `+0.000940` (`+5.41`) | `-0.000282` (`-1.78`) | `+0.000980` (`+3.99`) | `+0.001335` (`+6.02`) | `-0.000063` (`-0.36`) |
| `SE \| BP=2450` | 6 (`0`, `3/3`) | `+0.000800` (`+3.75`) | `-0.000456` (`-2.39`) | `+0.000797` (`+2.90`) | `+0.001238` (`+4.75`) | `-0.000103` (`-0.48`) |
| `SE \| BP=2562` | 5 (`0`, `3/2`) | `+0.000768` (`+3.12`) | `-0.000273` (`-1.27`) | `+0.000730` (`+2.34`) | `+0.000930` (`+3.31`) | `-0.000142` (`-0.59`) |
| `SE \| BP=1850` (all `SE` clusters pooled) | 48 (`0`, `18/30`) | `+0.000612` (`+3.78`) | `-0.000517` (`-3.45`) | `+0.000361` (`+1.65`) | `+0.000873` (`+4.36`) | `-0.000276` (`-1.72`) |

- **Assay sensitivity:** `Norwich_1190_clean` and `Norwich_1190_AADR` agreed in direction and magnitude on transversions across all benchmarks, and `Erfurt_EU` (`n = 11`) agreed closely with capture-only `Erfurt_EU_cap` (`n = 8`).

### 3.3 Focused Audit of `akbari4:I34375.TW` (`SE`, `mean_bp = 396`, `M`, `10.99×`, `mt = K1a9`)

A dedicated `5 cM` block-jackknife and mismatch-ratio audit ([`outputs/focal_i34375_f4_audit.tsv`](outputs/focal_i34375_f4_audit.tsv), [`outputs/focal_i34375_mj_stratum_ratios.tsv`](outputs/focal_i34375_mj_stratum_ratios.tsv)) showed that `akbari4:I34375.TW` is an exceptional genetic outlier in the full `9,426`-genome atlas:
1. **Sole `K1a9` carrier in Akbari (`1 / 9,426`):** Across all `9,426` capture assays, `akbari4:I34375.TW` is the only individual carrying any of the four canonical Ashkenazi maternal founder haplogroups (`K1a1b1a`, `K1a9`, `K2a2a1`, `N1b2`).
2. **Rank `#1 / 9,371` on Southern-Europe-controlled `Erfurt_ME_core` affinity:** `f4(I34375.TW, Han_DG; Erfurt_ME_core, Italy_IA_Etruscan) = +0.000704` (`Z = +3.85` all; `+0.000556`, `Z = +1.78` TV) — more than four times the `#2` assay across all `9,371` non-held captures (`+0.000161`) — alongside `f3(Mbuti; Erfurt_ME_core, I34375.TW)_tv = 0.06333`, consistent with mixed European–Levantine founder drift rather than pure ancient Levantine ancestry.
3. **Specific affinity to `Erfurt_ME_core` and `Norwich_1190` over every other reference and medieval Jewish stratum:** `f4(I34375.TW, Han_DG; Erfurt_ME_core, X)` is positive on both all SNPs and transversions against `Europe_Medieval_Ref` (`Z = +7.45` all / `+3.77` TV), `Italy_Roman_AG` (`+6.22 / +3.48`), `Anatolia_Byz` (`+5.84 / +3.79`), `Wave1_SE_27` (`+7.31 / +4.71`; Mbuti TV `+6.43`), `Levant_MLBA` (`+4.38 / +2.82`), `Druze_DG` (`+8.04 / +5.62`), `Palestinian_DG` (`+11.40 / +7.04`), `Italian_North_DG` (`+6.73 / +4.26`), `Erfurt_EU` (`+8.83 / +5.66`; capture-only `+5.18` TV), `Tarrega_West` (`+3.37 / +2.39`), and `Tarrega_Iberian` (`+5.24 / +2.70`), while remaining symmetric with `Norwich_1190_clean` (`Z = +1.67` all / `+0.20` TV; Mbuti TV `+0.09`), and positive for `Norwich_1190_clean` over `Europe_Medieval_Ref` (`Z = +3.84` all / `+2.55` TV).
4. **Uniform mismatch depression across all `12` `Erfurt_ME_core` profiles:** In the `SE`-local OOF-SVD fit, `I34375.TW`'s median adjusted mismatch ratio `r_all` is `0.9889` (`0.9788–0.9949`) against `Erfurt_ME_core` (`n = 12`) and `0.9925` against `Norwich_1190` (`n = 3`), versus `0.9972` against `Tarrega_West`, `0.9987` against `Erfurt_EU`, and `1.0010` against `Tarrega_Iberian`. Keeping embargoed attribution strictly neutral, these findings characterize `akbari4:I34375.TW` as a post-medieval (`396 BP`) `SE` individual with demonstrated `Erfurt_ME`/`Norwich`-like autosomal drift and `mt = K1a9`, warranting dedicated diploid `GLIMPSE2` + `ancIBD` analysis separate from the ancient Levantine Wave-1/Wave-2 cohort.

---

## 4. Sweep 2: Akbari `SE` Ancestry Structure (`n = 2,454`) and Wave-2 Expansion Discovery

![Sweep 2 Akbari SE ancestry clusters and Wave-2 discovery](figures/fig2_se_clusters_and_wave2.png)

Unsupervised Ward clustering (`K = 10`) on four orthogonal `Han_DG`-outgroup anchor $f_4$ axes (`Levant_MLBA vs Anatolia_IA_Hell`, `Levant_MLBA vs Europe_Medieval_Ref`, `Egypt_Ancient_AG vs Levant_MLBA`, `Iran_IA vs Levant_MLBA`) across all `2,450` non-held `SE` assays ([`outputs/sweep2_se_clusters_summary.tsv`](outputs/sweep2_se_clusters_summary.tsv), [`outputs/sweep2_se_individuals_atlas.tsv`](outputs/sweep2_se_individuals_atlas.tsv)) isolated a single core Levantine-like cluster (`SE_C01_Lebanon_Roman_Byz_SG`, `n = 73`, `25 F / 48 M`) distinct from Anatolian/Byzantine (`SE_C02`, `SE_C04`), Aegean/Neolithic (`SE_C03`), Armenian/Zagros (`SE_C05`), and Balkan/European-like (`SE_C06–SE_C10`) strata:

| `SE` Ancestry Cluster | `n` (`W1`, `F`/`M`) | Median `BP` | `spH_ErfME_Eur_tv` (`Z`) | `spH_ErfME_ItaIA_tv` (`Z`) | `spH_TarW_Eur_tv` | `spH_NorClean_Eur_tv` | `axH_LevMLBA_vs_Ana_tv` | `symH_ErfME_tv_Z` vs `W1` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SE_C01_Lebanon_Roman_Byz_SG` | 73 (`20`, `25/48`) | 2075 | `+0.001039` (`+6.43`) | `-0.000264` (`-1.78`) | `+0.000910` | `+0.001350` | `+0.000477` | `+1.55` |
| `SE_C02_Anatolia_Byz` | 264 (`5`, `101/163`) | 1800 | `+0.000625` (`+4.09`) | `-0.000611` (`-4.26`) | `+0.000434` | `+0.000861` | `+0.000017` | `-0.52` |
| `SE_C03_Greece_LBA` | 69 (`0`, `35/34`) | 6550 | `+0.000479` (`+2.70`) | `-0.001483` (`-9.15`) | `+0.000437` | `+0.000891` | `-0.000416` | `+13.66` |
| `SE_C04_Anatolia_Byz` | 85 (`2`, `38/47`) | 1500 | `+0.000453` (`+2.89`) | `-0.000722` (`-4.90`) | `+0.000300` | `+0.000736` | `-0.000227` | `-0.30` |
| `SE_C05_Armenia_IA` | 127 (`0`, `55/72`) | 2700 | `+0.000320` (`+2.14`) | `-0.000576` (`-4.08`) | `+0.000007` | `+0.000497` | `-0.000051` | `-14.12` |
| `SE_C06–SE_C10_Italy_IA_Etruscan` *(5 clusters)* | 1,832 (`0`, `848/984`) | 850–1420 | `-0.000614` to `+0.000040` | `-0.001261` to `-0.001102` | `-0.000793` to `-0.000078` | `-0.000384` to `+0.000325` | `-0.000511` to `-0.000329` | `-7.07` to `+1.21` |
| *Benchmark:* `WAVE1_SE_27` | 27 (`27`, `2/25`) | 2075 | `+0.000985` (`+5.73`) | `-0.000253` (`-1.60`) | `+0.000979` | `+0.001396` | `+0.000481` | `-0.11` |

### What Wave 1 (`n = 27`, `25 M : 2 F`) Missed — Ranked Wave-2 Candidates

The objective Wave-2 candidate table ([`outputs/wave2_expansion_candidates.tsv`](outputs/wave2_expansion_candidates.tsv), `n = 40` non-Wave-1 `SE` individuals, plus [`outputs/wave2_rival_clusters_ranked.tsv`](outputs/wave2_rival_clusters_ranked.tsv)) directly answers both parts of the Wave-2 expansion test:

1. **Tier 1 (`kin_link`, `n = 0`):** Zero non-Wave-1 Akbari assays show close kinship with any Wave-1 individual in either the full or `SE`-local OOF-SVD screens.
2. **Tier 2A (`strict Wave-1 ancestry twins`, `n = 10`: `5 F / 5 M`, `9/10` GLIMPSE2-ready `1.39×–12.34×`) and Tier 2B (`broad twins`, `n = 12`):** Every Tier 2A individual falls inside `SE_C01_Lebanon_Roman_Byz_SG`, within Wave-1's `95th`-percentile `4`-axis Mahalanobis envelope (`<= 2.550`), and satisfies `max |Z| < 2.0` across all `7` all-SNP and `7` transversion symmetry tests against `Wave1_SE_27`. Key omissions from Wave 1 include:
   - **`akbari4:I12682.AG.TW` (`mean_bp = 2079`, `F`, `12.34×`, `mt = U3b2`):** Separated by `4` years from Wave-1's `2075 BP` mean, sitting at the center of Wave-1's ancestry envelope (`d_mahal = 0.360`, `max|Z|_all = 0.80`, `max|Z|_tv = 0.37`), directly addressing Wave-1's `25 M : 2 F` female gap.
   - **Adjacent Hellenistic/Early Roman `SE_C01` twins (`1700–2001 BP`):** `I6858.AG` (`1965 BP`, `M`, `2.01×`, Tier 2A) and `I6863.AG.TW` (`1965 BP`, `F`, `2.16×`, Tier 2B) from the `#1`-ranked `SE|BP=1965` date pool; `I21587.AG` (`2001 BP`, `F`, `1.15×`, Tier 2B); `I22455.AG.TW` (`1916 BP`, `F`, `3.02×`, `mt = HV4a1`, Tier 2B — sample-ID series adjacent to Wave-1's `I22422–I22435`); `I37241.TW` (`1850 BP`, `M`, `3.72×`, Tier 2A); `I37242.TW` (`1850 BP`, `M`, `5.88×`, Tier 2A); `I42378.TW` (`1800 BP`, `M`, `8.14×`, Tier 2A); `I19431.AG.TW` (`1783 BP`, `F`, `3.00×`, Tier 2A); and `I13832.AG` (`1700 BP`, `F`, `2.48×`, Tier 2A), alongside three earlier Iron Age/Persian `SE_C01` twins (`I30011.TW` `2375 BP F`, `I13594.AG` `2562 BP F`, `I35977.TW` `2843 BP M`).
3. **Tier 3 (`rival non-Wave-1 SE date clusters`, `4` clusters, `n = 22` total [`18` unique to Tier 3], `8 F / 14 M`):** Four Roman Imperial (`1750–1850 BP`, `~100–200 CE`) non-Wave-1 `SE` cohorts equal or exceed Wave-1's pooled transversion specificity toward `Erfurt_ME_core`, `Tarrega_West`, and `Norwich_1190`:
   - `SE_C01_Lebanon_Roman_Byz_SG | BP=1800` (`n = 6`, `2 F / 4 M`; includes `#1` TV assay `I40330.TW`, `I7037.AG`, `I42377.TW`, `I42378.TW`, `I40331.TW`, `I6852.AG`): `spH_ErfME_Eur_tv = +0.001131` (`Z = +5.38`), `ItaIA_tv = -0.000188`, `symH_ErfME_tv_Z = +0.64`.
   - `SE_C01_Lebanon_Roman_Byz_SG | BP=1750` (`n = 8`, `3 F / 5 M`; `I36124–I36147`) and `SE_C02_Anatolia_Byz | BP=1750` (`n = 3`, `1 F / 2 M`; `I36121/123/128`): `spH_ErfME_Eur_tv = +0.001051` (`Z = +5.33`) and `+0.001318` (`Z = +5.11`), `TarW_tv = +0.001113`, `Nor_tv = +0.001536`. Several `I361xx` individuals show elevated Egyptian/African-related pull (`max|Z|_tv = 3.5–9.7` vs `Wave1_SE_27`, carrying `mt = M1a8`, `L3d2b`, `U6a7c`), making `I361xx` a distinct Levantine/North African–shifted Roman `SE` comparator rather than a Wave-1 twin.
   - `SE_C01_Lebanon_Roman_Byz_SG | BP=1850` (`n = 5`, `2 F / 3 M`; `I37236/241/242`, `I46811/818`): `spH_ErfME_Eur_tv = +0.000969` (`Z = +4.46`), `symH_ErfME_tv_Z = -0.11`.

---

## 5. Identifiability Bounds and Negative-Evidence Discipline

- **Cross-era kinship horizon:** Over `~45–53` generations (`~125 BCE` to `1190–1349 CE`), single-path IBD tracts average `~2 cM`; consequently, `0/80` Stage-2 pseudo-haploid `4`-way `>= 8–12 cM` passes rule against recent (`1st–4th` degree) cross-era kinship or unflagged duplicates without weighing against ancient ancestral continuity. Diploid `GLIMPSE2` imputation and `ancIBD` (`>= 4 cM`) remain required to resolve `4–8 cM` founder segments (for both `se_2075bp_cohort` Wave 1/2 and `akbari4:I34375.TW`).
- **Date and provenance limits:** Embargoed Akbari `region` (`SE`) spans the entire southeastern macro-region and uncalibrated `mean_bp` carries documented offsets (`> 100–500` years in Iberian controls). Genetic proximity to medieval European Jews or to `Wave1_SE_27` identifies objective sampling priorities for Wave-2 diploid follow-up without assigning archaeological site, community boundary, or ethno-religious identity.

## 6. Verification and Reproduction

Run `python3 -BS verify.py` from this directory to audit all `19` tracked TSV outputs, both PNG figures, denominator reconciliations, calibration bounds (`|med_z| < 0.05`), and cross-table invariants offline. Compute scripts live in [`scripts/`](scripts/):
1. [`scripts/01_audit_prior_screens.py`](scripts/01_audit_prior_screens.py) — prior `akbari_1240k/screen` audit.
2. [`scripts/02_prepare_bundles_and_anchors.py`](scripts/02_prepare_bundles_and_anchors.py) — bundle preparation and AADR `2M` anchor extraction (`geekom`).
3. [`scripts/03_sweep_kinship_and_stage2.py`](scripts/03_sweep_kinship_and_stage2.py) — Sweep 2 (`SE`-local) & Sweep 1 (full Akbari) OOF-SVD + Stage-2 validation (`geekom`).
4. [`scripts/04_affinity_fstats_and_se_clusters.py`](scripts/04_affinity_fstats_and_se_clusters.py) — `5 cM` block-jackknife $f_3$/$f_4$, Anchor/SE PCA, Ward clustering, and Wave-2 nomination (`geekom`).
5. [`scripts/05_audit_i34375_and_sensitivity.py`](scripts/05_audit_i34375_and_sensitivity.py) — focused `akbari4:I34375.TW` $f_4$ and stratum-ratio audit (`geekom`).
6. [`scripts/06_make_figures.py`](scripts/06_make_figures.py) — figure generation strictly from tracked `outputs/*.tsv`.
