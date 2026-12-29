# Study 13 Design: Coverage-Invariant Two-Copy EM Pattern Biographies, Time-Sliced Mediterranean Trajectories, and Jewish Core Precursor Tracing (`13_pattern_em_biographies`)

**Repository track:** `medieval_jewish_diaspora/13_pattern_em_biographies`  
**Status:** Pre-registered prior to scoring  
**Companion inputs (read-only):**
- Ratified `pattern_atlas 0.1.0` (`22b4e6b`, `pattern_atlas.models.{recognition, evolution, hierarchy}`)
- Frozen descriptive catalog `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`: `37,080` vertices including `3,131` connected `rare_pair` clusters [`3,204` two-copy haplotypes], `935` `local_combination` Markov chains, `13,801` `short_ld` templates, and `278` Jewish `ibd_clade` cores)
- Verified `14,478`-row Tàrrega-inclusive 45-panel genotype bundle (`merge_manifest.tsv` SHA-256 `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`), supplemented by `PRJEB107193` public calls for the `4` extra Tàrrega profiles (`ROQ1`, `ROQ10`, `ROQ11`, `ROQ15`) and `AADR v66.p1` public calls for `SB696.SG` and the `5` sparse Erfurt burials, plus `AADR v66.p1` calendar/assay metadata.

---

## 1. Scientific Motivation

[Study 12](../12_maghrebi_african_corridors/README.md) separated indigenous Maghrebi and strictly non-Maghrebi Sub-Saharan African transversions across `43` unimputed medieval Jewish burials and recovered unimputed local copy continuity at `P08` and `P04`, yet left two core bottlenecks unresolved:

1. **Binary conjunction attrition and capture-vs.-shotgun skew.** Under `50%` random marker masking, native binary `rare_pair` detection drops to `0.308×` (`BIOGRAPHIES.md` Module B1). In Study 12, that penalty caused `12 / 13` binary `MAGHREB_SPEC` `rare_pair` hits to fall on the `6` `.SG` shotgun burials while the `36` capture burials (`Erfurt .AG/.TW` and `Tàrrega`) collapsed to `1 / 928`, and excluded all `935` mesoscale `1–2.5 cM` `local_combination` chains. Exact two-copy EM recognition (`pattern_atlas.models.recognition`) removes this coverage bias (`1.005×` invariance under `50%` masking) and recovers `~3×` more sparse carriers across capture libraries, Bronze/Iron Age Levant, Punic, and time-sliced Mediterranean cohorts.
2. **Narrative plateau on timing and pathway.** Marginal allele frequencies alone cannot separate Bronze/Iron Age Levantine/Punic retention, Imperial Roman (`100 BCE–300 CE`) Mediterranean host ancestry, and Late Antique / Early Medieval (`300–1000 CE`) pulses. Combining coverage-invariant two-copy EM trajectories across time-sliced Mediterranean horizons with two scale-sensitive clocks—mesoscale `1–2.5 cM` vs. `< 0.5 cM` cis-coupling persistence and within-stratum cross-chromosome independent assortment—plus cross-scale precursor tracing across the `278` medieval Jewish `ibd_clade` cores directly tests these competing histories.

---

## 2. Competing Hypotheses

- **`H0` (Coverage / ascertainment / background artifact):** Apparent Maghrebi, Sub-Saharan, or Levantine pattern enrichments in medieval Jews vanish once exact two-copy EM removes `.SG`-vs.-`.AG` bias, once `LOCO PC1..PC10` + assay/coverage covariates are controlled, or when checked against the full `AllRare` (`65,451` `< 3%` MAF transversions) ascertainment control.
- **`H1` (Deep Bronze/Iron Age Levantine or Pre-Roman Punic retention):** Maghrebi and Sub-Saharan rare clusters enriched in medieval Jews already circulated at comparable frequency in Bronze/Iron Age Levant or Pre-Roman Punic populations and survive primarily as decoupled `< 0.5 cM` fragments rather than intact `1–2.5 cM` chains.
- **`H2` (Imperial Roman / Late Antique Mediterranean host baseline):** Medieval Jewish Maghrebi and Sub-Saharan pattern frequencies track the Imperial Roman (`100 BCE–300 CE`) or Late Antique (`300–600 CE`) Italian and Iberian curves, with decayed `1–2.5 cM` chain coupling and complete within-stratum cross-chromosome independent assortment by `1190–1349 CE`.
- **`H3` (Post-Roman / Early Medieval or Jewish-specific pulse):** Medieval Jews exceed every Pre-Roman and Imperial Roman European time-slice on Maghrebi and/or non-Maghrebi Sub-Saharan patterns, preserve elevated `1–2.5 cM` chain coupling relative to older cohorts (regional migrant-arrival signature), or retain significant within-stratum cross-chromosome co-carriage (implying entry within a few generations of `1190–1349 CE`).
- **`H4` (Stratified multi-layer composite history):** Distinct regional streams obey distinct chronological patterns—for example, Levantine and Anatolian/Aegean precursors dominate the `278` medieval Jewish `ibd_clade` cores, while indigenous Maghrebi and non-Maghrebi Sub-Saharan haplotypes track Roman-to-early-medieval Mediterranean arrivals that homogenized across chromosomes before the `1190–1349 CE` dispersal.

---

## 3. Cohort Architecture & Time Slices

All target and reference cohorts are strictly disjoint (zero shared `master_id` or `family_unit` with the medieval Jewish target panel):

### 3.1 Medieval Jewish Targets (`43` primary unimputed burials + `5` sparse logged separately)
- `Medieval_Jewish_All43` (`11` Tàrrega, `28` Erfurt, `4` Norwich) and `Medieval_Jewish_AG_TW_36` (strict capture-only sensitivity excluding all `.SG` libraries and `ROQ` WGS-derived calls where tested; plus `Erfurt_AG_TW_25` strict `1240k`/`Twist`).
- Strata: `Erfurt_ME` (`13`), `Erfurt_EU` (`12`), `Tarrega_Iberian` (`3`), `Tarrega_Western` (`4`), `Tarrega_All11` (`11`), `Norwich_4` (`4`).

### 3.2 Core Reference Corridors (Disjoint)
- `Maghreb_Prehistoric` (`< 500 BCE` Morocco/Tunisia), `Canary_Guanche`, `Numidia_Roman_Berber` (`31–152 CE` Algeria), `Maghreb_Core` (`Prehistoric + Guanche`).
- `SSA_WCS` (West/Central/Southern Sub-Saharan Africa), `SSA_East_Pure` (East Africa/Horn excluding Swahili/Nubia), `Swahili_Coast`, `Nubia_Kulubnarti`.
- `Levant_BA_IA` (`3500–300 BCE` Israel/Jordan/Lebanon/Syria/Palestine), `Levant_Rom_Med` (`300 BCE–1500 CE`).
- `Punic_Core_Med` (non-African Punic Mediterranean), `Punic_oAfrica` (North-African-shifted Punic outliers).
- `Med_NW_EUR_Null` (`medieval_nw_europe`, non-Jewish northwestern European baseline), `Eastern_EUR_Steppe` (medieval Poland / Slavic / Carpathian / Steppe comparator for `Erfurt-EU` dilution and `ibd_clade` core attribution).

### 3.3 Time-Sliced Mediterranean Host Trajectories (`>= 50k` autosomal SNPs, disjoint)
- **Italy (incl. Sicily & Sardinia):** `Italy_PreRoman` (`-1000..-100`), `Italy_Imperial` (`-100..300`), `Italy_LateAnt` (`300..600`), `Italy_EarlyMed` (`600..1000`), `Italy_HighLateMed` (`1000..1600`).
- **Iberia (`Spain`/`Portugal`/`Gibraltar`):** `Iberia_PreRoman` (`-1000..-100`), `Iberia_Rom_LateAnt` (`-100..600`), `Iberia_EarlyMed` (`600..1000`), `Iberia_Islamic_HighMed` (`1000..1600`).
- **Greece / Anatolia / Cyprus:** `AegeanAnat_PreRoman` (`-1000..-100`), `AegeanAnat_Rom_LateAnt` (`-100..600`), `AegeanAnat_Byz_Med` (`600..1600`).

---

## 4. Pre-Registered Validation Gates (`Module 0`)

Execution halts if any gate fails:

1. **`Gate0a_Atlas_And_Models`:** `atlas-catalog` `manifest.json` SHA-256 matches `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`; `3,131` `RareCluster`s (`1,067` with `m >= 3`), `935` `local_combination`s, `278` Jewish `ibd_clade` vertices (`52` metadata `multi_ge3` / `226` `pair_2`; `51` supported `>= 3` / `227` `== 2`).
2. **`Gate0b_ExtraMedieval_Concordance`:** Homozygote concordance `>= 0.9995` on `>= 200k` SNPs across overlapping Tàrrega (`ROQ2`, `ROQ3`, `ROQ4`, `ROQ5`, `ROQ7`, `ROQ12`, `ROQ13`), Norwich (`SB604.SG`, `SB605.SG`, `SB676.SG`), and Erfurt (`I13864.AG`, `I14852.AG.TW`) anchors plus bit-exact 2-bit packing roundtrip.
3. **`Gate0c_CoverageInvariance_MJ43`:** Masking `50%` of observed calls at random across the `43` medieval Jewish burials reproduces binary `rare_pair` collapse (`< 0.50×`) while exact two-copy EM mean `P(Z >= 1)` and `π_EM` stay within `[0.85×, 1.15×]` across informative clusters.
4. **`Gate0d_CohortDisjointness`:** Zero `master_id` overlap between the `48` medieval Jewish burials (`43` primary + `5` sparse) and any reference or time-sliced Mediterranean cohort.
5. **`Gate0e_AllRare_Parity`:** Reference-eligible `< 3%` MAF transversion count matches `RECOGNITION.md` (`65,451` markers across the `2,069` `reference` partition individuals).

---

## 5. Experimental Modules

### Module 1: Coverage-Invariant Two-Copy EM Enrichment, Time-Sliced Curves & Unsupervised Outlier-to-Source
- Fit all `3,131` `RareCluster` models (`fit_rare_cluster` on `catalog`, yielding `3,204` rare haplotypes), all `3,660` `short_ld` two-copy models, and all `935` `local_combination` Markov chains (`fit_chain_model` on `catalog`), keeping all fitted `theta` and transitions strictly frozen when scoring cohorts.
- **Exp 1A (Orthogonal EM Corridor Census & Sparse Carrier Recovery):** Classify rare haplotypes (`3,204`) and `local_combination`s (`935`) into strictly orthogonal source corridors using coverage-unbiased `π_EM` ratios (`>= 5×` target vs. rival continental sources and `>= 0.03` target `π_EM`, `NW_EUR < 0.005`, plus `EastEurasia_Americas_Oceania < 0.01` and `Paleo_Meso_NonAfrica < 0.01` to purge basal Out-of-Africa / East-Eurasian shared alleles while leaving downstream Mediterranean recipients `Punic_Core_Med`/`Italy_PreRoman` unconstrained): `MAGHREB_SPEC`, `AFRO_MAGHREB`, `SSA_WCS_SPEC`, `SSA_EAST_NUBIA_SPEC`, `SSA_NON_MAGHREB_BROAD`, `LEVANT_BA_IA_SPEC`, `PUNIC_MED_SPEC`, and `EASTERN_EUR_SPEC`. Quantify exact carrier recovery gain (`EM P >= 0.5` and expected chromosome count `2 * sum(π_EM)` vs. binary pair hits) across `Medieval_Jewish_All43`, `AG/TW` capture-only, each cemetery/stratum, and all `20+` reference and time-sliced Mediterranean cohorts (with capture-only sensitivity and Mann–Whitney / permutation tests over per-individual `LOCO PC1..PC10`-residualized carrier burden).
- **Exp 1B (`AllRare` `65,451`-TV Ascertainment Control):** Score the full `65,451` `< 3%` MAF transversion pool (`AllRare`) across the same orthogonal corridors and time-sliced Italy/Iberia/Aegean-Anatolia/Levant cohorts to separate `rare_pair` discovery-panel ascertainment from true cohort trajectories.
- **Exp 1C (Unsupervised Outlier-to-Source Discovery):** Without pre-specifying any donor corridor, identify every `m >= 3` rare cluster and `local_combination` carried in medieval Jews (`>= 2` burials at `P >= 0.50` or `>= 1` burial at `P >= 0.80` with `>= 2` minor draws) whose `Med_NW_EUR_Null` `π_EM < 0.003`, and retrieve its top ancient panel, geographic region, and earliest calendar horizon across all `14,478` genomes.

### Module 2: Chronological Arrival Biographies & Mesoscale Cis-Coupling Clock
- **Exp 2A (West Eurasian Chronological Arrival Biographies):** For every medieval-Jewish-carried Maghrebi, Sub-Saharan, Afro-Maghrebi, and Levantine rare cluster (`P >= 0.50` in `>= 1` primary burial), compute exact `π_EM` across the `8` West Eurasian archaeological eras (`Paleo_Meso` through `Post_Med`, excluding `jewish`), `LOCO PC1..PC10` + assay + coverage-controlled temporal slopes (`t_adj`, `p_adj`), earliest West Eurasian vs. source-corridor confident carrier (`P >= 0.80`, `>= 1` minor draw), and `biographies.json` archetype alignment.
- **Exp 2B (Two-Scale Cis-Coupling Clock: `1–2.5 cM` vs. `< 0.5 cM`):** Compare mesoscale `local_combination` two-copy chain coupling (`mean_dll = E[log P_chain - sum log P_indep_part]` across `>= 2` observed parts) against `< 0.5 cM` rare-cluster leave-one-marker-out Brier/LL gain (`leave_one_marker_out_predictions`) within `Medieval_Jewish_All43` (and `AG/TW` capture-only), `Italy_Imperial`, `Italy_LateAnt`, `Iberia_Rom_LateAnt`, `Iberia_Islamic_HighMed`, `Levant_BA_IA`, `Maghreb_Core`, `SSA_WCS`, and `Med_NW_EUR_Null`, stratified by Maghrebi/African-enriched vs. Levantine-enriched vs. genome-wide background patterns.

### Module 3: Jewish `ibd_clade` Core Precursor Tracing & Within-Stratum Cross-Chromosome Assortment Clock
- **Exp 3A (`B4` Cross-Scale Precursor Tracing on `278` Jewish `ibd_clade` Cores — Dual Scale `rare_cluster` + `short_ld`):** For all `278` Jewish `ibd_clade` vertices (`52` metadata `multi_ge3` / `226` `pair_2`; `51` supported `>= 3` / `227` `== 2`), map each core's contributors onto our unified panel and run exact paired carried (`mean P >= 0.35`, `>= 2` core carriers at `P >= 0.50`) vs. matched uncarried overlapping control (`mean P < 0.05`) tests at BOTH nested scales: (1) `< 0.5 cM` `< 3%` MAF `RareCluster` haplotypes and (2) `0.5 cM` two-copy `short_ld` templates (`3,660` windows, overlapping `278 / 278` Jewish cores at a median of `12` windows/core). Measure disjoint non-Jewish ancient carrier rates (`P >= 0.80` and `mean P`, strictly excluding all `48` medieval Jewish burials and the `5` non-Jewish IBD connectors) across `20` regional/era buckets via paired Wilcoxon tests across cores (stratified by `Pure_MJ`, `Multi_ge3`, `Pair_2`, `Erfurt_ME`, `Erfurt_EU`, `Tarrega`, `Norwich`, and `Cross_Site` subsets).
- **Exp 3B (Within-Stratum Cross-Chromosome Independent-Assortment Clock):** Within `Medieval_Jewish_All43` (pooled), `Medieval_Jewish_AG_TW_36`, and strictly within each homogeneous stratum (`Erfurt_ME`, `Erfurt_EU`, `Tarrega_All11`, `Norwich_4`), plus heterogeneous positive controls (`Italy_Imperial`, `Iberia_Islamic_HighMed`, `Punic_oAfrica`), test whether per-individual carrier burdens across unlinked chromosomes (evaluated on both `RareCluster EM` and `AllRare` transversions, residualized on call rate and assay) are overdispersed relative to `1,000` within-stratum chromosome-permuted nulls (`N1b`), paired with calibrated F1/F2/F3 synthetic migrant-injection power benchmarks.

---

## 6. Identifiability Bounds & Negative-Evidence Rules

- **Archive gaps:** Public `AADR v66.p1` + `8baa81f0...` contain `0` ancient Maghrebi genomes after `152 CE`, `0` post-`100 BCE` high-coverage Egyptian genomes, `2` Late Antique and `0` Early Medieval Sicilian genomes, and `8` Imperial Roman Iberian genomes. Time-sliced host benchmarks therefore directly characterize Rome/Lazio + northern Italy, Late Antique/Early Medieval/Islamic Iberia, Greece/Anatolia, and Bronze/Iron Age Levant, leaving medieval North African and Sicilian intermediaries unmeasured directly.
- **Assay parity:** Every primary conclusion must preserve direction under capture-only (`AG/TW`) restriction and check `AllRare` (`65,451` TVs) concordance.
- **Negative evidence:** Unpowered time-slices (`n < 10`), sparse `ibd_clade` cores with zero overlapping rare clusters, and `P < 0.50` absences are logged explicitly and never interpreted as absence of ancestry or exclusion of shorter tracts.
