# Orthogonal Maghrebi vs. Sub-Saharan African Corridors and Unimputed Local Copy Continuity in Medieval Jewry (`12_maghrebi_african_corridors`)

**Repository track:** `medieval_jewish_diaspora/12_maghrebi_african_corridors`  
**Pre-registered design:** [DESIGN.md](DESIGN.md)  
**Primary figure:** [figures/maghrebi_african_corridors.png](figures/maghrebi_african_corridors.png) ([PDF](figures/maghrebi_african_corridors.pdf))

![Orthogonal Maghrebi vs. Sub-Saharan African corridors and unimputed local copy continuity](figures/maghrebi_african_corridors.png)

## Takeaway

Separating indigenous Maghrebi, shared Afro-Maghrebi, and strictly non-Maghrebi Sub-Saharan African transversions across all `43` high-coverage unimputed medieval Jewish primary burials (`11` Tàrrega, `28` Erfurt, `4` Norwich) shows that medieval European Jewry carried **both** a low-level indigenous Maghrebi ancestry layer (`3.56×–4.62×` NW Europe, exceeding ancient Levant and core Punic baselines and matching Imperial Roman Italy/Iberia) **and** a distinct non-Maghrebi Sub-Saharan African layer absent from ancient Maghreb (`0/3,700` to `0/5,400` in `Maghreb_Core`; `8.91×` NW Europe and `2.18×` Roman Italy on West/Central/Southern African derived transversions). Both layers appear across Norwich, Tàrrega, and Erfurt—highest in `Tàrrega-Iberian` and `Erfurt-ME` and diluted `2.5×–5.4×` in `Erfurt-EU`—aligning with a shared pre-dispersal Mediterranean source rather than post-1306 Tàrrega-only Iberian confinement. Applying unimputed raw-transversion multi-copy decomposition (`genetic_kinship.reconstruction.haplotype.fit_multicopy_cluster`) and modern-focal phase review (`genetic_kinship.phase_review 0.2.6`, zero ancient imputation, `0/38` negative-control false positives per configuration) recovers continuous single-copy sharing on `P08` (`chr3:94–102 Mb`) across Tàrrega (`ROQ2`, `ROQ7`), Erfurt (`I14737.AG`, `I13870.AG`), modern Turkish Sephardic (`sephardic6tur`), and modern `1000 Genomes` Iberian/Latin-American carriers (`HG02236`, `HG01979`, `HG01271`), splits `P04` (`chr8:32–36 Mb`) into distinct Maghrebi (`SB676.SG` + ancient Maghreb + Spanish `IBS` `HG01623`/`HG01630`) versus non-Maghrebi (`I13863.AG.TW` + `268 BCE` Late Punic Spain `I18193.AG`) copies, and surfaces a cross-cemetery pericentromeric Sub-Saharan haplotype at `chr16p11.2` (`34.3–35.1 Mb`) alongside a `17.7 kb` human-derived Maghrebi tract at `chr4:150.75 Mb`.

---

## Provenance and Validation Gates

This review-only study uses the ratified `pattern_atlas 0.1.0` (`9b93941`) `atlas-catalog` (`manifest.json` SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, `37,080` vertices including `7,578` `rare_pair` vertices across `8,425` `< 3%` MAF transversions and `281,176,608` projection cells), `adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`, and the `14,478`-row Tàrrega-inclusive `merged_45panel_tarrega` genotype bundle (`8baa81f0...`), supplemented by `PRJEB107193` calls for the `7` extra Tàrrega burials (`ROQ1/5/7/10/11/12/15`), `AADR v66.p1` `2M` archaic references (`Chimp.REF`, `AltaiNeanderthal.DG`, `Vindija.DG`, `Denisova3.DG`, `Ust-Ishim`, `Tianyuan`), `1000 Genomes Phase 3` phased GRCh37 BCFs, and public `Behar/khazar3` (`n = 1,774`) and `Gladstein-Hammer` (`n = 272`) arrays ([inputs.tsv](outputs/inputs.tsv)). All five pre-registered validation gates passed ([validation_gates.tsv](outputs/validation_gates.tsv)):

| Gate | Requirement | Observed Result | Status |
|---|---|---|---|
| `Gate0a_RatifiedAtlas_Verify` | `pattern_atlas 0.1.0`, manifest `91f503e7...`, `37,080` vertices (`7,578` `rare_pair`, `8,425` columns) | `pa=0.1.0; manifest=91f503e7c065; v=37080; rp=7578; rp_cols=8425; sld=13801` | PASS |
| `Gate0b_ExtraMedieval_Concordance` | `>= 0.9995` homozygote concordance on `>= 200k` SNPs across `8` medieval anchors | `1.000000` across all `8` anchors (`619,591–1,059,267` shared calls) | PASS |
| `Gate0c_2M_Archaic_Polarity` | `>= 0.995` transversion concordance on `4` anchors against `AADR 2M` | `1.000000` on all `4` anchors (`I22852.AG`, `R70.SG`, `I18193.AG`, `KPN015.AG`); `304,555/304,555` matched, `0` flipped | PASS |
| `Gate0d_CohortDisjointness` | `0` overlap between medieval Jewish target (`43`) and reference corridors; `Maghreb = 47`, `Levant >= 130` | `mj_primary=43; mj_overlap=0; Maghreb=47 (Pre=26, Guanche=21); Numidia=4; SSA_WCS=43; SSA_East=31; Swahili=76; Nubia=65; PunicCore=381; Levant=137` | PASS |
| `Gate0e_RarePair_ProjectionsParity` | `0` mismatches against native `atlas-catalog` `projections.zip` | `0 / 2,630,400` mismatches across `200` sampled `rare_pair` vertices | PASS |

In addition, Module 2 polarity checks recorded `HGDP00672.DG` natural homozygosity across `chr3:46–52 Mb` (`0 / 1,461` heterozygotes) and `HG02236` (`1000G`) homozygote agreement with raw `ROQ2` calls on `P08` (`94.50%`, `n = 855`).

---

## Module 1: Orthogonal Maghrebi vs. Sub-Saharan African Corridor Discovery

### Experiment 1B: Orthogonal Transversion Panels Across `304,555` Autosomal Sites

Constructing strictly disjoint allele panels from `304,555` clean autosomal transversions separates indigenous Maghrebi ancestry from both shared Afro-Maghrebi variation and non-Maghrebi Sub-Saharan African ancestry ([exp1b_transversion_panel_census.tsv](outputs/exp1b_transversion_panel_census.tsv), [exp1b_cemetery_stratum_rates.tsv](outputs/exp1b_cemetery_stratum_rates.tsv), [exp1b_individual_corridor_profile.tsv](outputs/exp1b_individual_corridor_profile.tsv)):

| Orthogonal Panel (`n` TVs) | `Maghreb_Core` | `SSA_WCS` / `East` | `Med_NW_EUR_Null` | `Levant_ME` | `Punic_Core` | `Roman_Italy` | `Roman_Iberia` | `Medieval_Jewish_All43` (`k/n`) | `MJ_AG_TW_Only` (`k/n`) | Key MWU `p` (`All43` / `AG_TW`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `TV_Maghreb_Indig_5x` (`62`, non-Nean) | `24.73%` | `1.24%` / `1.61%` | `0.311%` (`30/9,658`) | `0.509%` | `0.573%` | `0.985%` | `1.208%` | **`1.105%`** (`17/1,538`, `3.56×`) | **`1.272%`** (`15/1,179`, `4.10×`) | `p_NW=9.87e-6`, `p_Lev=0.0112`, `p_Pun=0.0090` (`AG_TW`: `p_Lev=0.0082`) |
| `TV_Maghreb_Indig_5x_Der` (`11`, human-der.) | `24.87%` | `1.82%` / `1.43%` | `0.615%` (`11/1,788`) | `0.685%` | `0.879%` | `0.843%` | `1.302%` | **`2.190%`** (`6/274`, `3.56×`) | **`2.844%`** (`6/211`, `4.62×`) | `p_NW=2.35e-3`, `p_It=0.0166`, `p_Lev=0.0102` (`AG_TW`: `p_It=3.90e-3`, `p_Ib=0.0326`) |
| `TV_Afro_Maghreb_Der` (`70`, human-der.) | `23.54%` | `25.17%` / `17.69%` | `0.321%` (`35/10,922`) | `0.405%` | `0.536%` | `1.015%` | `1.748%` | **`1.385%`** (`26/1,878`, `4.32×`) | **`1.561%`** (`23/1,473`, `4.87×`) | `p_NW=1.67e-8`, `p_Lev=1.56e-5`, `p_Pun=3.37e-5` (`AG_TW`: `p_It=0.0311`) |
| `TV_SSA_WCS_Der` (`212`, human-der., `0%` Mag.) | `0.000%` (`0/3,700`) | `22.82%` / `0.000%` | `0.018%` (`6/33,147`) | `0.098%` | `0.065%` | `0.074%` | `0.141%` | **`0.161%`** (`9/5,578`, `8.91×`) | **`0.161%`** (`7/4,344`, `8.90×`) | `p_NW=4.06e-8`, **`p_It=0.0104`**, `p_Pun=3.86e-3` (`AG_TW`: `p_It=0.0222`) |
| `TV_SSA_East_Nubia_Der` (`33`, human-der., `0%` Mag.) | `0.000%` (`0/567`) | `0.000%` / `10.33%` | `0.152%` (`8/5,256`) | `0.294%` | `0.355%` | `0.421%` | `0.425%` | **`0.782%`** (`7/895`, `5.14×`) | **`0.571%`** (`4/700`, `3.75×`) | `p_NW=4.74e-4`, `p_Lev=0.0297` (`Norwich_4`: `3/99 = 3.030%`, `p_NW=1.23e-6`) |
| `TV_SSA_Broad_Der` (`307`, human-der., `0%` Mag.) | `0.000%` (`0/5,400`) | `31.12%` / `13.72%` | `0.098%` (`47/47,987`) | `0.205%` | `0.214%` | `0.373%` | `0.576%` | **`0.383%`** (`31/8,095`, `3.91×`) | **`0.441%`** (`28/6,343`, `4.51×`) | `p_NW=1.27e-6`, `p_Lev=0.0254`, `p_Pun=9.71e-4` |

Key diagnostics from Experiment 1B:
- **Indigenous Maghrebi signal survives assay, `G/C`-vs-`A/T`, and archaic filters.** Restricting to `AG/TW` capture libraries strengthens `TV_Maghreb_Indig_5x` (`1.272%`, `AC/GT-only = 1.299%`) and `TV_Maghreb_Indig_5x_Der` (`2.844%`, `AC/GT-only = 3.000%`), weighing against `.SG` shotgun or `ATLAS` `G/C`-over-`A/T` artifacts. In the wider `TV_Maghreb_vs_Levant_15` panel (`303` TVs), `Medieval_Jewish_All43` (`298/7,665 = 3.888%`) matches `Levant_MiddleEast` (`3.858%`) and `Roman_Italy` (`3.650%`, `p = 0.0154`) while sitting below `Roman_Iberia` (`4.796%`).
- **Non-Maghrebi Sub-Saharan African ancestry stands independently of indigenous Maghreb.** All three Sub-Saharan derived panels (`TV_SSA_WCS_Der`, `TV_SSA_East_Nubia_Der`, `TV_SSA_Broad_Der`) are strictly `0.000%` in `Maghreb_Core` (`0/3,700`, `0/567`, `0/5,400`), `Maghreb_Prehistoric`, and `Canary_Guanche`. Yet `Medieval_Jewish_All43` stays elevated `8.91×` over NW Europe and `2.18×` over Roman Italy (`p = 0.0104`) on `TV_SSA_WCS_Der`, and `5.14×` over NW Europe on `TV_SSA_East_Nubia_Der`.
- **Cemetery and stratum gradient aligns with shared pre-dispersal Mediterranean inheritance diluted in `Erfurt-EU` (`H3`).** On `TV_Afro_Maghreb_Der` and `TV_SSA_Broad_Der`, the two Mediterranean-shifted strata—`Tarrega_Iberian_3` (`2.410%`, `0.743%`) and `Erfurt_ME_14` (`1.884%`, `0.607%`)—both exceed `Roman_Italy` (`p = 0.0012–0.0273`) and sit `2.5×–5.4×` above `Erfurt_EU_11` (`0.767%`, `0.137%`), matching dilution by northern/eastern European admixture in `Erfurt-EU`. Conversely, `TV_Maghreb_Indig_5x` and `TV_SSA_WCS_Der` remain elevated in `Erfurt_EU_11` (`0.871%`, `p_NW = 4.68 × 10^-4`; `0.198%`, `p_NW = 3.83 × 10^-8`), showing that Afro-Maghrebi tracts were not confined to a single medieval cemetery or stratum.

### Experiment 1A: Ratified `atlas-catalog` `rare_pair` Corridor Census (`5` Sensitivity Tracks)

Screening all `7,578` `rare_pair` vertices against disjoint reference corridors recovers `197` carried orthogonal hits across the `43` medieval Jewish burials ([exp1a_rarepair_corridor_census.tsv](outputs/exp1a_rarepair_corridor_census.tsv), [exp1a_medieval_rarepair_hits.tsv](outputs/exp1a_medieval_rarepair_hits.tsv)):

| Corridor Tag (`n` vtx / `4-Mb` bins) | `all_vertices` (`k/n`, `p_NW`) | `unique_4mb_loci` (`k/n`, `p_NW`) | `excl_chr16p11_SB676` (`k/n`, `p_NW`) | `AG_TW_capture_only` (`k/n`, `p_NW`) | `non_neanderthal` (`k/n`, `p_NW`) |
|---|---|---|---|---|---|
| `MAGHREB_SPEC` (`111` / `63`) | `13/1,513` (`0.859%`, `4.59e-3`) | `12/980` (`1.225%`, `2.21e-3`) | `10/1,439` (`0.695%`, `3.55e-2`) | `1/928` (`0.108%`, `0.893`)* | `13/1,373` (`0.947%`, `3.10e-3`) |
| `AFRO_MAGHREB` (`120` / `81`) | `14/1,721` (`0.814%`, `1.75e-3`) | `13/1,233` (`1.054%`, `2.57e-3`) | `13/1,631` (`0.797%`, `2.78e-3`) | `11/1,067` (`1.031%`, `3.32e-3`) | `13/1,509` (`0.862%`, `3.25e-4`) |
| `SSA_WCS_SPEC` (`649` / `274`) | `78/8,382` (`0.931%`, `1.00e-14`) | `41/4,480` (`0.915%`, `1.45e-4`) | `39/7,286` (`0.535%`, `3.55e-3`) | `31/5,004` (`0.620%`, `1.40e-6`) | `48/6,602` (`0.727%`, `6.52e-6`) |
| `SSA_EAST_NUBIA_SPEC` (`103` / `77`) | `9/1,529` (`0.589%`, `0.144`) | `8/1,266` (`0.632%`, `0.255`) | `9/1,461` (`0.616%`, `0.120`) | `8/994` (`0.805%`, `0.065`) | `8/1,408` (`0.568%`, `0.188`) |
| `SSA_BROAD` (`523` / `242`) | `83/7,706` (`1.077%`, `4.10e-22`) | `40/4,370` (`0.915%`, `8.78e-6`) | `46/6,921` (`0.665%`, `3.19e-7`) | `40/4,963` (`0.806%`, `4.67e-7`) | `56/6,057` (`0.925%`, `6.35e-13`) |

*\*Capture-grid attrition note:* On `MAGHREB_SPEC`, `12/13` carried hits occur on the `6` `.SG` shotgun burials (`SB604/605/676.SG`, `I14738/14740/14847.SG`) and `1/928` on capture (`I13868.AG` at `P09`) because `7/13` vertices pair a SNP outside the `1,145k` capture target list. Direct comparison on the paired `.AG` capture libraries of `I14738`, `I14740`, and `I14847` replicates every covered marker (`I14738.AG` matches `(0,0)` at `chr17:3.30 Mb` and `0` at `chr17:16.82 Mb`; `I14740.AG` matches `0` at `chr4:150.75 Mb`; `I14847.AG` samples the opposite heterozygote allele), showing assay-coverage ascertainment rather than shotgun artifact. On `SSA_BROAD`, strictly `AG/TW` capture-only (`40/4,963 = 0.806%`, `17/36` burials) remains elevated over NW Europe (`p = 4.67 × 10^-7`), Levant (`p = 7.22 × 10^-4`), core Punic (`p = 1.30 × 10^-4`), Roman Italy (`p = 0.0359`), and Roman Iberia (`p = 0.0245`).

### Experiment 1C: Cold Genome-Wide Pocket Rediscovery Outside `P01–P20`

Scanning `694` clean `4-Mb` autosomal bins (`40` hits across `5` corridors; [exp1c_cold_genomewide_pockets.tsv](outputs/exp1c_cold_genomewide_pockets.tsv)) recovers known Study 10 pockets (`P07` `#1/694` in `I14852.AG.TW`, `LLR = +6.916`; `P04` in `SB676.SG` carrying the `567 kb` Maghrebi tag `vtx_06c9c6d8975f059f` shared with `6/11` ancient Maghreb including `15,000 BP` `TAF014.AG`, `oub002.SG`, `I22862/66/67/580.AG`, and `3` modern Spanish `IBS` cis-carriers `HG01623/1630/1705` in `1000G Phase 3`; `P17` `chr10:22–26 Mb` in `I13870.AG`, `ROQ3`, `ROQ5`, `SB605.SG`) and surfaces three newly prioritized cross-cemetery loci outside `P01–P20`:

1. **`chr16:34.3–35.1 Mb` (`chr16p11.2`, `0.02 cM` pericentromeric recombination desert):** `56` overlapping `SSA_WCS`/`SSA_BROAD` `rare_pair` vertices carried across **five burials spanning all three cemeteries** (`SB676.SG` `51` vtx, `ROQ7` `12`, `I14852.AG.TW` `6`, `I14737.AG` `3`, `ROQ11` `1`). Inspecting all `14` unique constituent transversions against `AADR 2M` archaics shows a retained ancestral African pericentromeric block (all `5` chimp-called sites carry the ancestral allele purged to `0/100` in NW Europe) combined with modern-human-derived African mutations at `34,630,924` and `35,090,006` (`Altai=Vindija=Denisova=2`, African haplotype `= 0`, `vtx_1ab1ebf9446d7fb1`). In `1000G Phase 3`, `184` people carry the tag in cis (`ACB/LWK/MSL/YRI/ESN/GWD/ASW/PUR/CLM`, clean HWE, `0` non-Hispanic Europeans). Crucially, genome-wide Sub-Saharan elevation persists when `chr16p11` and `SB676` are excluded (`excl_chr16p11_SB676`: `SSA_BROAD` `46/6,921`, `p_NW = 3.19 × 10^-7`, `p_Levant = 9.45 × 10^-4`).
2. **`chr4:150.75 Mb` (`vtx_c2b50dd37906e8e6`, `17.7 kb`, `both_human_derived = 1+1`, `MAGHREB_SPEC`):** Carried by two Erfurt burials (`I14740.SG`, `I14847.SG`) alongside `3/9` ancient Maghreb (`TAF014.AG`, `IAM.4.plus.5.WGC.SG`, `I22867.AG`), `1/3` `Punic_oAfrica`, and `3/55` Roman Iberia (`0/15` SSA_WCS, `0/57` Punic Core, `0/27` Levant, `0/185` NW Europe).
3. **`chr13:97.9–98.3 Mb` (`AFRO_MAGHREB`):** Three overlapping vertices spanning all three cemeteries (`SB605.SG` `vtx_2b9d7a74725e218f`; `ROQ2` and `I13867.AG` sharing `vtx_f9b6c0d877e738ae`; `ROQ2` `vtx_80efac65d42afe74`), carried in `3/10–3/12` ancient Maghreb and `4/23–9/20` `SSA_WCS`.

---

## Module 2: Unimputed Multi-Copy Decomposition and Modern-Focal Phase Review

All Module 2 analyses treat ancient genomes strictly as raw unimputed `SingleAllele` draws (zero ancient imputation).

### Experiment 2A: Raw-Transversion Multi-Copy Splits (`fit_multicopy_cluster`)

Running `genetic_kinship.reconstruction.haplotype.fit_multicopy_cluster` on pure raw transversions across `12` loci recovers `C >= 2` competing copies at `7` intervals ([exp2a_multicopy_clusters.tsv](outputs/exp2a_multicopy_clusters.tsv), [exp2a_pairwise_raw_tv.tsv](outputs/exp2a_pairwise_raw_tv.tsv)):

| Locus (`chrom:Mb`) | `k` | Raw TVs | `C` | LOCO Gain | Copy Partition (raw-TV clustering) | Key Pairwise Raw-TV `O/E` Diagnostics |
|---|---|---|---|---|---|---|
| `P04_chr8_32_36Mb` | `13` | `368` | **`3`** | **`+17.59`** | `C0(SB676.SG + 6 ancient Maghreb + I13864.AG)` \| `C2(I13863.AG.TW, I18193.AG)` \| `C1(I24194.AG, SFI-15.SG, ROQ3)` | `SB676 × oub002 = 1.001`; `I13863 × Maghreb = 1.48–1.80`; `500 kb` scan locates `I13863` divergence at `34.5–35.5 Mb` (`14/40` vs `SB676`, `14/29` vs `I22866`) |
| `P07_chr3_28_32Mb` | `12` | `467` | **`2`** | **`+7.15`** | `C0(I14852.AG.TW, I13870.AG, I18522.AG, mota.DG + 6 EastAfr)` \| `C1(ROQ3, I13864.AG)` | `I14852 × I13870 = 7/77 (0.640)`; `I14852 × I13864 = 33/145 (1.773)` |
| `P14_chr8_14_16Mb` | `4` | `603` | **`2`** | **`+6.54`** | `C0(SB605.SG, I13865.AG)` \| `C1(SB604.SG, I13864.AG)` | `SB605 × I13865 = 23/181 (1.082)`; `I13865 × I13864 = 26/138 (1.636)` |
| `chr3p21_46_52Mb` | `9` | `359` | **`2`** | **`+5.38`** | `C0(I22852.AG, R70.SG, HGDP00672/635/568.DG)` \| `C1(ROQ13, KPN015.AG, ROQ3, I13864.AG)` | `I22852 × HGDP635/568 = 0.268/0.401`; `I22852 × KPN015 = 1.504`; `R70 × KPN015 = 1.685` |
| `chr3p21_49_52Mb` | `8` | `138` | **`2`** | **`+3.72`** | `C0(I22852.AG, ROQ13, HGDP00635.DG, HGDP00568.DG)` \| `C1(HGDP00672.DG, KPN015.AG, ROQ3, I13864.AG)` | `ROQ13 × I22852 = 0/16 (0.000)`; `ROQ13 × HGDP635 = 0/32 (0.000)`; `ROQ13 × KPN015 = 4/16 (1.808)` |
| `NOVEL_chr16p11_32_36Mb` | `8` | `35` | **`2`** | **`+4.37`** | `C0(SB676.SG, ROQ7, I14852.AG.TW, I14737.AG, ROQ11)` \| `C1(SB604.SG, ROQ3, I13864.AG)` | All `5` medieval carriers group together apart from non-carriers across `3` cemeteries |
| `NOVEL_chr13_96_100Mb` | `6` | `455` | **`2`** | **`+4.21`** | `C1(ROQ2, I13867.AG)` \| `C0(SB605.SG, SB604.SG, ROQ3, I13864.AG)` | Separates `vtx_f9b6c0d877e738ae` co-carriers `ROQ2 + I13867.AG` from upstream `SB605.SG` |

The five single-copy (`C = 1`, `loco_gain = 0.00`) loci reflect heterozygote pseudohaploid TV sparsity (`P08` `14–46` shared TVs on het pairs; `P02` `k = 4`), sub-cM tract scale (`NOVEL_chr4_149_152Mb`), or narrow genetic span (`chr3p21_46_48Mb`, `0.59 cM`; `P17`, `k = 6`).

### Experiment 2B: Modern-Focal `phase_review` (`0.2.6`, `190` Runs Across `9` Loci)

Placing phased modern `1000 Genomes` carriers (or naturally homozygous `HGDP00672.DG`) in `P0`, unphased `Behar/khazar3` modern carriers in `D`, and raw unimputed ancient burials in `S` yields **`0 / 38` negative-control false positives** (`continuous` or `phase_error`) under `study40_replay` and **`0 / 38`** under `default_uncal` ([exp2b_phase_review.tsv](outputs/exp2b_phase_review.tsv), [exp2b_raw_tv_diagnostics.tsv](outputs/exp2b_raw_tv_diagnostics.tsv)):

| Locus & Comparison (`study40_replay`) | Layout | Role | `elig` / `used_tv` | Event Label | `sp_map (p)` | `tv_map (sh)` | `fh_tv (sh)` | `sp_p_bg` | Interpretation |
|---|---|---|---|---|---|---|---|---|---|
| `P08` (`96–100 Mb`): `HG01979 + sephardic6tur + ROQ2` | `PDS` | target | `1` / `27` | **`continuous`** | `continuous (0.929)` | `continuous (0.869)` | `continuous (0.974)` | `0.0000` | Unimputed `ROQ2` + Turkish Sephardic single copy (`sens 7/7`) |
| `P08` (`96–100 Mb`): `HG02236 + sephardic6tur + ROQ2` | `PDS` | target | `1` / `27` | **`continuous`** | `continuous (0.901)` | `continuous (0.879)` | `continuous (0.979)` | `0.0000` | Replicates across independent `1000G` anchor (`sens 7/7`) |
| `P08` (`96–100 Mb`): `HG02236 + HG01979 + I14737.AG` | `PPS` | target | `1` / `46` | **`continuous`** | `continuous (0.900)` | `continuous (0.698)` | `continuous (0.923)` | `0.0000` | Two-phased modern anchor + unimputed Erfurt `I14737.AG` |
| `P08` (`96–100 Mb`): `HG02236 + ROQ2 + ROQ7` | `PSS` | target | `1` / `52` | **`continuous`** | `continuous (0.784)` | `continuous (0.822)` | `continuous (0.945)` | `0.0000` | Shared unimputed Tàrrega copy (`94–102 Mb` flanks: `0.736`) |
| `P08` (`96–100 Mb`): `HG02236 + ROQ2 + I14737.AG` | `PSS` | target | `1` / `31` | **`continuous`** | `continuous (0.757)` | `continuous (0.527)` | `continuous (0.757)` | `0.0000` | Cross-site Tàrrega–Erfurt continuous copy (`flanks: 0.680`) |
| `P08` (`96–100 Mb`): `HG02236 + ROQ2 + I13870.AG` | `PSS` | target | `1` / `35` | **`continuous`** | `continuous (0.673)` | `continuous (0.630)` | `continuous (0.769)` | `0.0000` | Second unimputed Erfurt burial (`flanks: 0.611`; `O/E = 0.274`) |
| `P08` (`94–102 Mb`): `NA19138 (YRI) + ROQ2 + I14737.AG` | `PSS` | `african_donor` | `1` / `61` | `combined` | `combined (0.593)` | `bg_sub (0.168)` | `bg_sub (0.083)` | `0.0037` | West African donor shows recombination boundary (`112.21 cM`) |
| `P04` (`32–36 Mb`): `HG01623 (IBS) + SB676.SG + I22866.AG` | `PSS` | `target_maghreb` | `1` / `74` | **`continuous`** | `continuous (0.601)` | `bg_sub (0.327)` | `continuous (0.525)` | `0.0024` | Norwich `SB676.SG` + `3882 BCE` Tunisia on Spanish `IBS` anchor |
| `P04` (`32–36 Mb`): `HG01630 (IBS) + SB676.SG + I22866.AG` | `PSS` | `target_maghreb` | `1` / `74` | **`phase_error`** | `phase_err (0.624)` | `phase_err (0.519)` | `continuous (0.715)` | `0.0092` | Same Maghrebi copy with `HG01630` phase switch (`62.50 cM`) |
| `P04` (`32–36 Mb`): `HG01188 + I13863.AG.TW + SB676.SG` | `PSS` | `cross_copy_test` | `1` / `60` | `unresolved` | `bg_sub (0.547)` | `bg_sub (0.103)` | `bg_sub (0.031)` | `0.5466` | Weighs against single-copy sharing between `I13863` and `SB676` |
| `P07` (`28–32 Mb`): `NA19440 (LWK) + I14852.AG.TW + I13870.AG` | `PSS` | target | `1` / `62` | `unresolved` | `phase_err (0.511)` | `continuous (0.727)` | `continuous (0.754)` | `0.0517` | Raw TVs favor shared East African copy (`O/E = 0.673`); likely `NA19440` switch |
| `chr3p21` (`46–48 Mb`): `HGDP00672.DG + I22852.AG + R70.SG` | `PSS` | target | `1` / `25` | `unresolved` | `combined (0.286)` | `boundary (0.373)` | `continuous (0.572)` | `0.0538` | `0.59 cM` low-recombination span limits `sp_map`; `fh_tv` favors sharing |
| `chr3p21` (`46–48 Mb`): `HGDP00672.DG + I22852.AG + KPN015.AG` | `PSS` | `neg_unrelated_afr` | `1` / `20` | `background_subgroup` | `bg_sub (0.733)` | `bg_sub (0.253)` | `bg_sub (0.280)` | `0.7326` | Unrelated African-admixed Viking control rejected |
| `NOVEL_chr4_150Mb` (`149–152.5 Mb`): `HG01047 + I14740 + I14847` | `PSS` | `target_novel_maghreb` | `1` / `74` | `background_subgroup` | `bg_sub (0.927)` | `bg_sub (0.131)` | `bg_sub (0.107)` | `0.9266` | Bounds `17.7 kb` Maghrebi tag as short ancient tract, not `3.5 Mb` IBD |
| `NOVEL_chr16p11` (`32–36 Mb`): `HG02722 + SB676.SG + ROQ7` | `PSS` | `target_novel` | `0` / `3` | `unresolved` | `continuous (0.425)` | `continuous (0.619)` | `continuous (0.901)` | `0.0192` | `0.02 cM` pericentromeric desert fails TV/half-window guard (`elig=0`) |
| `P08` neg controls (`NA12878`, `ROQ3`) | `PSS` | `neg_*` | `1` / `31, 76` | `background_subgroup` | `bg_sub (0.732, 0.714)` | `bg_sub (0.132, 0.033)` | `bg_sub (0.084, 0.019)` | `0.732, 0.714` | `0/38` negative-control false positives across all `9` loci |

---

## Limitations and Negative-Evidence Bounds

- **Sparse and low-recombination intervals remain bounded as unassessable or unresolved.** `phase_review` eligibility (`elig = 0`) withheld formal calls on `chr16p11.2` (`0.02 cM`, `3–4` thinned TVs), `chr3p21 49–52 Mb` (`0.35 cM`, `0` right-half TVs), `P08` `Behar/Tartu` with `I14737.AG` (`5` TVs), and `P02` `Behar/Tartu` (`3` TVs). Absence of a `continuous` label on `P14` (`2.8–8.0 cM` with `HG02613`), `P02` (`26–35` thinned TVs), `NOVEL_chr4_150Mb` (`3.5 Mb`), or `NOVEL_chr13_98Mb` (`3.5 Mb`) weighs against full-window recent IBD with the tested `1000G` anchor rather than excluding shorter sub-Mb shared tracts.
- **Assay ascertainment affects binary `rare_pair` conjunctions.** Because `7/13` carried `MAGHREB_SPEC` `rare_pair` vertices use a marker outside the `1,145k` capture panel, capture-only `rare_pair` scans under-count Maghrebi tags (`1/928`), whereas additive single-SNP transversion panels (`Exp 1B`) remain fully powered on capture libraries (`15/1,179`, `4.10×` NW Europe). Never interpret an absent `rare_pair` hit as evidence of absence.
- **No direct historical date or route claim beyond genetic constraints.** Genetic overlap across Norwich (`1190 CE`), Tàrrega (`1348 CE`), and Erfurt (`14th century`) places both the Maghrebi and Sub-Saharan layers in European Jewish ancestors before `1190 CE`, while leaving exact Roman, Byzantine, or early Islamic entry dates and intermediary communities open.

---

## Output Files and Reproduction

| File | Description |
|---|---|
| [outputs/inputs.tsv](outputs/inputs.tsv) | SHA-256 provenance manifest for all public inputs and software versions |
| [outputs/validation_gates.tsv](outputs/validation_gates.tsv) | Five pre-registered atlas, bundle, polarity, disjointness, and projection-parity gates |
| [outputs/exp1a_rarepair_corridor_census.tsv](outputs/exp1a_rarepair_corridor_census.tsv) | `5`-track `rare_pair` corridor enrichment census vs. NW Europe, Roman Italy/Iberia, Levant, Punic |
| [outputs/exp1a_medieval_rarepair_hits.tsv](outputs/exp1a_medieval_rarepair_hits.tsv) | Full catalog of `197` carried orthogonal `rare_pair` hits across the `43` primary burials |
| [outputs/exp1b_transversion_panel_census.tsv](outputs/exp1b_transversion_panel_census.tsv) | Reference-corridor and archaic polarity summary across `7` transversion panels |
| [outputs/exp1b_cemetery_stratum_rates.tsv](outputs/exp1b_cemetery_stratum_rates.tsv) | Site, stratum, capture-only, and comparator derived rates with block-jackknife SE and MWU `p` |
| [outputs/exp1b_individual_corridor_profile.tsv](outputs/exp1b_individual_corridor_profile.tsv) | Per-burial transversion rates and `rare_pair` counts across `43` primary + `5` sparse burials |
| [outputs/exp1c_cold_genomewide_pockets.tsv](outputs/exp1c_cold_genomewide_pockets.tsv) | Cold `4-Mb` genome-wide pocket scan (`40` hits across `694` clean bins) |
| [outputs/exp2a_multicopy_clusters.tsv](outputs/exp2a_multicopy_clusters.tsv) | Raw-TV `fit_multicopy_cluster` partitions and LOCO gains across `12` loci |
| [outputs/exp2a_pairwise_raw_tv.tsv](outputs/exp2a_pairwise_raw_tv.tsv) | Pairwise raw-TV opposing-homozygote counts and `O/E` ratios for all `12` loci |
| [outputs/exp2b_phase_review.tsv](outputs/exp2b_phase_review.tsv) | All `190` `phase_review 0.2.6` runs (`default_uncal` and `study40_replay`) across `9` loci |
| [outputs/exp2b_raw_tv_diagnostics.tsv](outputs/exp2b_raw_tv_diagnostics.tsv) | Raw-TV `P0`-homozygote `O/E` and phased heterozygote left/right allele splits for `PSS` cases |

Run the standalone offline verifier locally (standard library only):

```bash
python3 -B medieval_jewish_diaspora/12_maghrebi_african_corridors/verify.py
```

Regenerate the summary figure locally from committed TSVs:

```bash
python3 -B medieval_jewish_diaspora/12_maghrebi_african_corridors/make_figure.py
```
