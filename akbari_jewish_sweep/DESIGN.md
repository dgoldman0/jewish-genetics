# Pre-Registered Study Design: Medieval Jewish Cohort Sweep Against the Akbari 2026 `1240K` Capture Atlas (`n = 9,426`) and `SE` Macro-Region (`n = 2,454`)

## 1. Scientific Questions and Scope

This study conducts a pre-registered, two-tier sweep of canonical medieval European Jewish ancient genomes (Erfurt, Tàrrega, Norwich) against the newly ingested Akbari et al. (2026) `1240K` capture cohort (`PRJEB106907` / Harvard Dataverse `doi:10.7910/DVN/7RVV9N`, `n = 9,426` assays) and its `SE` macro-region subset (`n = 2,454`), while directly testing the Wave-2 expansion question for the pre-ascertained `27`-person `SE` `2075/2026 BP` cohort (`se_2075bp_cohort`):

1. **Prior-evidence reconciliation:** Reconcile every pre-existing lead in `adna-cross-site-kinship/akbari_1240k/screen/outputs/` (joint historical fit `9,371 × 14,399`, shared-map internal fit `9,426 × 9,426`, native-map internal fit `9,426 × 9,426`, and `188` Stage-2 validation tests) involving the `jewish` panel (`376` source-panel profiles; `88` owned profiles; `38` Erfurt/Tàrrega/Norwich rows) or any of the `27` Wave-1 `SE` individuals, plus inspect sub-threshold tails in the read-only score matrices before running fresh fits.
2. **Sweep 1 — Medieval Jewish Cohort × Full Akbari `1240K` (`n = 9,426`; `9,371` non-held):**
   - Structure-adjusted kinship and haplotype-segment screening of all `42` medieval Jewish individuals against all `9,426` Akbari capture assays (separating the `55` cross-atlas identity-held assays), followed by native Stage-2 validation (`4`-way pHMM, `6`-class substitution balance, `135`-pair unrelated peer null, `pedigree_model`, and `22`-chromosome LOCO `Genetic Kinship`) on qualifying or top cross-era leads.
   - Genome-wide allele-sharing and specificity ranking (outgroup-$f_3$ and specificity $f_4$ on all SNPs and transversions only, with `5 cM` block-jackknife SEs) across all `9,426` Akbari individuals and `region × date` clusters relative to each canonical medieval Jewish stratum, locating where the `27` Wave-1 individuals sit in the full-atlas distribution.
3. **Sweep 2 — Medieval Jewish Cohort × Akbari `SE` Macro-Region (`n = 2,454`; `2,450` non-held) and Wave-2 Expansion Discovery:**
   - Re-fit an **SE-local** kin-free reference-projection OOF-SVD basis strictly on unrelated, damage-clean, non-held `SE` assays (`n = 2,170`), removing ancestry-axis compression from `SW`/`C`/`E`/`N` Europeans, and rescore both `MJ_42 × SE_2454` (`103,068` pairs) and `Wave1_27 × SE_2454` (`66,231` pairs), validating newly surfaced leads via Stage-2 local-peer testing.
   - Unbiased multivariate ancestry mapping (PCA projection + Levant-vs-Anatolia/Egypt/Europe/Iran/Caucasus/North Africa $f_4$ profiling) across all `2,454` `SE` individuals to test directly:
     - **(a) Wave-1 boundary and missing neighbors/females:** Whether additional non-Wave-1 `SE` individuals (including females, adjacent dates around `~1950–2150 BP`, or other sample-number series) are close relatives or genetically indistinguishable cluster-mates of the `27` Wave-1 individuals.
     - **(b) Rival `SE` clusters:** Whether distinct `SE` date × ancestry clusters across Iron Age, Hellenistic, Roman, Late Antique, Byzantine, or Medieval periods show equal or stronger allele-frequency affinity to Erfurt, Tàrrega, and Norwich than the `27` Wave-1 seed.

## 2. Neutral Attribution, Public-Data Boundary, and Read-Only Inputs

- **Public-data boundary:** Strictly public datasets only (`AADR v66.p1`, `PRJEB106907` / Akbari 2026 Dataverse `10.7910/DVN/7RVV9N`, `PRJEB53475` Erfurt, `PRJEB107193` Tàrrega, `PRJEB55223` Norwich, and `genetic-networks` reviewed bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` from release `5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2`). All input file paths, byte sizes, and SHA-256 digests are recorded in [`outputs/inputs.tsv`](outputs/inputs.tsv).
- **Neutral embargoed labeling:** Akbari et al. (2026) archaeological sites, burial contexts, and cultural affiliations are embargoed; all Akbari assays retain strictly neutral identifiers (`I*`, `region`, `mean_bp`, `sex`, `mt_library_labels`). Demonstrated genetic affinity (shared alleles, $f$-statistics, PCA position, segment support) is kept strictly distinct from inferred historical, geographic, or cultural identity.
- **Chronology caution:** Prior cross-validation on 35 exact-match Iberian assays (`akbari_1240k/screen/outputs/date_controls.tsv`) established that Akbari `mean_bp` can diverge from published radiocarbon intervals by `> 100–500` years in a subset of samples. Accordingly, `mean_bp` is used for descriptive grouping and exploratory comparison, never as a hard exclusion filter during screening or cluster discovery.

## 3. Pre-Registered Cohorts, Strata, Exclusions, and Reference Anchors

### 3.1 Medieval Jewish Query Cohort (`n = 42` individuals across `6` canonical strata + `2` supplementary individual-only pools)

All medieval Jewish profiles are placed on the common `704,968`-marker autosomal Akbari capture mask (subset of the `1,243,531`-SNP GRCh37 `2M` compatibility grid after standard `chr6:25–35 Mb` and `chr8:7–13 Mb` exclusions, containing `137,825` transversions; `694,508` unambiguous non-A/T, non-C/G sites overlap `roquetes_11_called.npz` and `norwich_3_clean_2m.npz`, verified at `100.000%` allele concordance on `ROQ4` and `ROQ7`):

| Stratum | `n` | Members (`genetic_id`) | Source & QC handling |
|---|---:|---|---|
| `Erfurt_ME_core` | 12 | `I13861.AG`, `I13863.AG.TW`, `I13864.AG`, `I13865.AG`, `I13867.AG`, `I13870.AG`, `I14736.AG`, `I14737.AG`, `I14739.AG`, `I14741.AG.TW`, `I14851.AG`, `I14903.AG` | `8baa81f0...` bundle (`.AG`/`.AG.TW`, UDG-treated) |
| `Erfurt_I14852` | 1 | `I14852.AG.TW` | `8baa81f0...` bundle; kept strictly separate from `Erfurt_ME_core` (open grave-41 chronology, `ROQ7` bridge) |
| `Erfurt_EU` | 11 | `I13862.AG`, `I13866.AG`, `I13868.AG`, `I13869.AG`, `I14738.SG`, `I14740.SG`, `I14847.SG`, `I14850.AG`, `I14853.AG`, `I14897.AG.TW`, `I14904.AG` | `8baa81f0...` bundle (`8` capture + `3` shotgun `.SG`; capture-only sensitivity verified) |
| `Tarrega_West` | 4 | `ROQ1`, `ROQ4`, `ROQ5`, `ROQ7` | `roquetes_11_called.npz` (`PRJEB107193`, `5 bp` end-masked merged capture+WGS calls) |
| `Tarrega_Iberian` | 3 | `ROQ2`, `ROQ3`, `ROQ13` | `roquetes_11_called.npz` (`PRJEB107193`, `5 bp` end-masked) |
| `Norwich_1190` | 3 | `SB604.SG`, `SB605.SG`, `SB676.SG` | `norwich_3_clean_2m.npz` (`PRJEB55223`, damage-masked `2M` calls); flagged `tv_only_guard = 1` (non-UDG shotgun); transversion-only primary inference + AADR raw-call sensitivity check |
| `Erfurt_Other` *(kinship sweep only)* | 4 | `I14846.AG`, `I14855.AG`, `I14898.AG`, `I14901.AG` | `8baa81f0...`; scored in pairwise kinship sweeps, excluded from canonical pooled strata |
| `Tarrega_Supp` *(kinship sweep only)* | 4 | `ROQ10`, `ROQ11`, `ROQ12`, `ROQ15` | `roquetes_11_called.npz`; scored in pairwise kinship sweeps, excluded from canonical pooled strata |

### 3.2 Akbari Capture Target Cohort, Identity Holds, and `tv_only_guard`

- **Full Akbari capture panel:** `9,426` assays (`SW = 3,284`, `SE = 2,454`, `C = 2,215`, `E = 980`, `N = 493`).
- **Identity-held exclusions (`n = 55` full; `n = 4` in `SE`):** All `55` capture assays flagged as cross-atlas duplicates in `akbari_1240k/outputs/identity_audit.tsv` (bidirectional `22`-autosome `p0 / baseline <= 0.65`) are tracked explicitly (`identity_held = 1`), excluded from SVD reference bases and peer pools, and reported separately from the `9,371` non-held full (`2,450` non-held `SE`) primary denominators.
- **Damage guard (`tv_only_guard = 1`; `n = 56` full; `n = 16` in `SE`):** Assays with any non-UDG (`minus` / `ss.minus`) library in `capture.tsv` are excluded from SVD reference bases and Stage-2 peer pools. Any kinship lead or affinity outlier involving a `tv_only_guard = 1` assay (or `Norwich_1190`) requires independent transversion replication.
- **Wave-1 seed roster (`n = 27`, all inside `SE`, `0` identity-held, `0` `tv_only_guard`):** All `27` individuals in `se_2075bp_cohort/Akbari-SE-2075BP-ENA.tsv` (`17` `I15851–I15870` at `2075 BP`, `8` `I22422–I22435` at `2075 BP`, `2` `I22378`/`I22381` at `2026 BP`; `25 M : 2 F`).

### 3.3 Outgroups and Capture-Matched Ancient Comparators for $f_3$/$f_4$ and PCA

To prevent capture (`.AG`/`.TW`) versus shotgun (`.SG`) allelic attraction from biasing rankings, primary ancient baselines are selected strictly from UDG-treated capture (`.AG`/`.TW`) primary rows in `8baa81f0...` and `AADR v66.p1` `2M` (`tv_only_guard = 0`), supplemented by `Mbuti.DG` (`n = 15`), `Han.DG` (`n = 46`), and modern `.DG` reference groups (`Palestinian.DG`, `Druze.DG`, `BedouinB.DG`, `Italian_North.DG`) for interpretability:

- **Outgroups:** `Mbuti.DG` (`n = 15`), `Han.DG` (`n = 46`) from `AADR v66.p1` `2M.geno.zst`.
- **Ancient capture baselines (`.AG`/`.TW`):**
  - `Levant_MLBA` (`Israel_MLBA`, `n = 27`, `BP 3300–3853`) and `Jordan_LBA` (`n = 19`, `BP 3234–3385`)
  - `Levant_IA` (`Israel_Phoenician` Akhziv, `n = 12`, `BP 2542–2761`, plus `Israel_IA1`/`IA2` `.AG` from AADR)
  - `Egypt_Ancient_AG` (`Egypt_AbusirelMeleq_ThirdIntermediatePeriod.AG` + `Ptolemaic.AG`, `n = 3`)
  - `Anatolia_IA_Hell` (`Turkey_Ancient`, `n = 20`, `BP 2126–2593`) and `Anatolia_Byz` (`Turkey_Medieval_Byzantine` + `Turkey_LateAntiquity_Byzantine`, `n = 39`, `BP 650–1478`)
  - `Italy_Roman_AG` (`Italy_Sicily_ImperialRoman_Sicilia` + `Italy_Basilicata_LateAntiquity_Roman`, `n = 16`, `BP 1250–1998`) and `Italy_IA_Etruscan` (`Italy_Lazio_IA_c_IA_d_Etruscan` + `Italy_Tuscany_IA_a_IA_b_Etruscan`, `n = 26`)
  - `Greece_LBA` (`Greece_Crete_LBA` + `Greece_LBA`, `n = 27`)
  - `Tunisia_Punic` (`n = 29`, `BP 2224–2503`)
  - `Armenia_IA` (`Armenia_BagheriTchala_EIA` + `Armenia_Brardzryal_IA_Urartian`, `n = 23`) and `Iran_IA` (`Iran_Hasanlu_IA`, `n = 15`)
  - `Europe_Medieval_Ref` (`Germany_Schleswig_LateMedieval` `n = 9` + `Spain_Medieval` `n = 6`, `n = 15`, non-Jewish capture baseline)
- **Shotgun Levantine check (reported alongside, never pooled with capture):** `Lebanon_Roman_Byz_SG` (`Lebanon` `Beirut`/`Qornet ed-Deir`/`Ej-Jaouze` `.SG` in `8baa81f0...`).

## 4. Pre-Registered Statistical Methods, Thresholds, and Negative-Evidence Rules

### 4.1 Kinship Prescreening and Stage-2 Validation (`genetic-network-discovery 0.10.0`)

- **Toolkit versions:** Verified at startup (`adaptive_kinship 0.6.0`, `genetic_kinship 0.2.7`, `genetic_network 0.10.0`).
- **Sweep 1 (Full Akbari basis):** Native `prescreen_global.fit_oof_svd` (`rank = 25`, `3` chromosome folds `chrom % 3`, `seed = 42`, `emb_seed = 99`, `cal_seed = 777`) on all `9,426` Akbari + `42` medieval Jewish profiles (`N = 9,468`) over the `704,968`-marker uniform Akbari capture mask (`137,825` TVs), fitting the reference-projection SVD basis strictly on non-held, `tv_only_guard = 0`, `unrelated_set = 1` Akbari assays (`n = 7,876`). Evaluate all `42 × 9,371 = 393,582` non-held `MJ × Akbari` pairs (and `42 × 55 = 2,310` held pairs separately), plus check `Wave1_27 × 9,399` Akbari pairs.
- **Sweep 2 (SE-local basis):** Native `prescreen_global.fit_oof_svd` (`rank = 25`, `3` folds, `seed = 42`) on all `2,454` `SE` + `42` medieval Jewish profiles (`N = 2,496`), fitting the reference-projection SVD basis strictly on non-held, `tv_only_guard = 0`, `unrelated_set = 1` `SE` assays (`n = 2,170`). Evaluate all `42 × 2,450 = 102,900` non-held `MJ × SE` pairs (`168` held separately) AND all `27 × 2,427 = 65,529` `Wave1_27 × other non-held SE` pairs (plus `351` internal `Wave1 × Wave1` pairs).
- **Assessability & nomination thresholds:**
  - Minimum assessable overlap: `ov_all >= 20,000` and `ov_tv >= 4,000`.
  - Qualifying kinship lead: `z_all >= 4.0` and `z_tv >= 2.0` (with no hard `r_all <= 0.975` ceiling, explicitly testing the sub-threshold `0.975–0.990` tail omitted by `akbari_1240k/screen`).
  - For Stage-2 follow-up (`tools.stage2_validate`, `--peer-k 30`, `--peer-min-ratio 0.94`, `--null-peers 15`, `--min-cm 8.0`, `--with-pedigree-model`, `--with-genetic-kinship --loco`, excluding `tv_only_guard = 1`, `identity_held = 1`, and `MJ` / `related` rows from peer pools): validate **every** qualifying lead in Sweep 1 and Sweep 2, plus at least the top `25` cross-era `MJ × Akbari` leads and top `25` `Wave1_27 × other SE` leads ranked by `z_all` (with `z_tv >= 1.5`) even if below the nominal cutoff.
- **Stage-2 numerical pass rule:** Concordant `4`-way pHMM interval `>= 12 cM` (all-SNP and TV, both directions), `0/135` null matches on all and TV, `>= 5/6` concordant substitution classes, `22/22` TV LOCO non-null `Genetic Kinship` stability, and regional peer provenance audit (`peers.tsv`).
- **Negative-evidence discipline:** Reconcile `tested`, `held_excluded`, `assessable`, `nominated`, `validated`, and `passed` for every pool in `outputs/pool_denominators.tsv`. Keep routine misses in summary denominators rather than inflating network edges. Never read an absent `>= 8–12 cM` pseudo-haploid segment as refuting deep ancestral continuity across `~45–53` generations.

### 4.2 Genome-Wide Affinity Ranking ($f_3$, $f_4$) and SE Wave-2 Cluster Discovery

- **Block-jackknife $f$-statistics:** Compute unbiased allele-frequency products (`p_A` from pseudohaploid calls, `1` copy per individual, equal weight per individual within pooled strata) in `5 cM` contiguous autosomal genetic-map blocks (`~560–700` blocks) on BOTH `all` observed Akbari capture sites (`711,580`, or `694,508` unambiguous sites for Tàrrega/Norwich) and `transversions` only (`139,195` / `126,905`):
  - Outgroup-$f_3(\text{Mbuti}; \text{MJ\_stratum}, \text{Akbari}_i)$ for all `9,426` assays across all `6` canonical strata (`Erfurt_ME_core`, `Erfurt_I14852`, `Erfurt_EU`, `Tarrega_West`, `Tarrega_Iberian`, `Norwich_1190`).
  - Specificity $f_4(\text{Mbuti}, \text{MJ\_stratum}; \text{Akbari}_i, \text{Baseline})$ and $f_4(\text{Han}, \text{MJ\_stratum}; \text{Akbari}_i, \text{Baseline})$ against capture-matched `Europe_Medieval_Ref`, `Anatolia_IA_Hell`, `Levant_MLBA`, `Levant_IA`, and `Egypt_Ancient_AG`.
  - Cluster-level summaries aggregating all non-held assays by `(region, date_bin)` and fine-grained `(region, exact_mean_bp)` (`n >= 3`) across all `9,426` assays and within `SE` (`n = 2,454`).
- **SE (`n = 2,454`) PCA & Levant-vs-Neighbor profiling:**
  - Fit a West Eurasian/Near Eastern PCA basis on the capture-matched ancient reference anchors (`Levant_MLBA`, `Levant_IA`, `Egypt_Ancient_AG`, `Anatolia_IA_Hell`, `Anatolia_Byz`, `Greece_LBA`, `Italy_IA_Etruscan`, `Italy_Roman_AG`, `Tunisia_Punic`, `Armenia_IA`, `Iran_IA`, `Europe_Medieval_Ref`) on transversions and all SNPs, and project all `2,454` `SE` assays + `6` medieval Jewish strata (preventing sample-size skew from dominant Akbari dates!). Also compute an internal `SE` SVD/PCA directly on `2,170` unrelated `SE` assays to check fine internal `SE` substructure.
  - Compute per-individual $f_4$ coordinates across all `2,454` `SE` assays:
    - Levantine vs Anatolian axis: $f_4(\text{Mbuti}, \text{Akbari}_i; \text{Levant\_IA}, \text{Anatolia\_IA\_Hell})$
    - Levantine vs European axis: $f_4(\text{Mbuti}, \text{Akbari}_i; \text{Levant\_MLBA}, \text{Europe\_Medieval\_Ref})$
    - Egypt vs Levant axis: $f_4(\text{Mbuti}, \text{Akbari}_i; \text{Egypt\_Ancient\_AG}, \text{Levant\_MLBA})$
    - Iran/Caucasus vs Levant axis: $f_4(\text{Mbuti}, \text{Akbari}_i; \text{Iran\_IA}, \text{Levant\_MLBA})$
    - Direct symmetry with Wave-1 core: $f_4(\text{Mbuti}, X; \text{Akbari}_i, \text{Wave1\_27})$ across $X \in \{\text{Erfurt\_ME\_core}, \text{Levant\_MLBA}, \text{Anatolia\_IA\_Hell}, \text{Egypt\_Ancient\_AG}, \text{Europe\_Medieval\_Ref}, \text{Iran\_IA}\}$ (all SNPs and TV-only).
- **Pre-registered Wave-2 expansion nomination criteria (`outputs/wave2_expansion_candidates.tsv`):**
  - **Criterion A (`kin_link`):** Non-Wave-1 individual passing `z_all >= 4.0 & z_tv >= 2.0` (or top `25` SE-local rank) with any Wave-1 individual.
  - **Criterion B (`wave1_ancestry_twin`):** Non-Wave-1, non-held `SE` individual with `>= 200,000` called markers whose standardized multivariate distance (`D_w1`) from the Wave-1 centroid on the `4` anchor $f_4$ axes (`Levant-Anatolia`, `Levant-Europe`, `Egypt-Levant`, `Iran-Levant`) is within the `95th` percentile of Wave-1's own internal distribution AND whose max `|Z|` against the Wave-1 centroid across all `6` symmetry tests (`Erfurt_ME`, `Levant_MLBA`, `Anatolia_IA_Hell`, `Egypt_Ancient_AG`, `Europe_Medieval_Ref`, `Iran_IA`) is `< 2.0` (all SNPs and TV), flagging sex (`F` vs `M`), `mean_bp`, and coverage (`mean_coverage >= 0.8x` for GLIMPSE2 readiness).
  - **Criterion C (`high_mj_rival_cluster`):** Distinct `SE` `(mean_bp, ancestry_cluster)` groups (`n >= 3` non-Wave-1 individuals) whose cluster-mean `Erfurt_ME_core` and `Tarrega_West` specificity $f_4(\text{Mbuti}, \text{MJ}; \text{Cluster}, \text{Anatolia\_IA\_Hell})$ and outgroup-$f_3$ rank in the top `10%` of `SE` clusters or equal/exceed Wave-1's mean.

## 5. Identifiability Bounds

1. **Kinship horizon:** Pseudo-haploid Stage-2 `4`-way pHMM (`>= 8–12 cM`) detects `1st–4th` degree relatives (and occasionally strong `5th`-degree or founder-endogamous pairs) but has very low single-pair sensitivity across `~45–53` generations (`~125 BCE` to `1190–1349 CE`), where expected single-path IBD segment length is `~2 cM`. Zero passing cross-era Stage-2 pairs does not refute ancestral continuity.
2. **Assay matching:** Capture (`1240K`/`Twist`) versus shotgun (`.SG`) allelic attraction can shift all-SNP $f_3$/$f_4$ by `1–3` Z-units on high-coverage targets (especially `Norwich_1190` and shotgun Erfurt rows). Every primary claim requires concordant direction and significance on **transversions only** and on capture-only strata (`Erfurt_ME_core`, `Erfurt_EU_cap`, `Tarrega_West`).
3. **Geography and cultural identity:** `Akbari` metadata provides only `5` macro-regions (`SW`, `SE`, `C`, `E`, `N`) and uncalibrated `mean_bp`. Genetic similarity between an embargoed `SE` cluster and medieval European Jews demonstrates shared ancient ancestry (e.g., Levantine/Eastern Mediterranean genetic heritage) and guides sampling priorities for Wave 2, without assigning site provenance or ethno-religious identity.
