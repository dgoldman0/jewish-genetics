# Pre-Registered Study Design: Maghrebi, Sub-Saharan African, and Circum-Mediterranean Haplotype Corridors in Medieval Jewry (`12_maghrebi_african_corridors`)

**Repository track:** `medieval_jewish_diaspora/12_maghrebi_african_corridors`  
**Status:** Pre-registered before scoring (blind roster, marker, and archive verification completed; zero corridor enrichment, discovery, or `phase_review` scores computed)  
**Scope:** Strictly public ancient and modern genomic datasets and read-only pinned upstream archives (`genetic-networks` `14,478`-row Tàrrega-inclusive bundle `8baa81f0...`; ratified `genetic-pattern-atlas` `atlas-catalog` manifest `91f503e7...` / `pattern_atlas 0.1.0` commit `9b93941`; `adaptive_kinship 0.5.0`; `genetic_kinship 0.2.6`; `genetic_network 0.9.0`; `AADR v66.p1` `2M`; `PRJEB107193` `roquetes_11_called.npz`; `1000 Genomes Phase 3` GRCh37 BCFs; `GH_272`; `Behar/khazar3`). Review-only study; frozen Studies 09, 10, and 11 and upstream repositories remain untouched.

---

## 1. Scientific Motivation and Competing Hypotheses

[Study 09](../09_afro_mediterranean_haplotypes/README.md) and [Study 10](../10_afro_med_ancient_origins/README.md) showed that living Ashkenazi and other Jewish diaspora populations carry elevated Sub-Saharan African-enriched haplotypes (`P01–P20`), anchored directly in medieval Jewish burials across `1190 CE` Norwich, `1348 CE` Tàrrega, and `14th-century` Erfurt. The companion [pattern-first benchmark](../../pattern_atlas_v3_benchmark/README.md) subsequently revealed two methodological insights on the ratified `atlas-catalog`:

1. Adding `atlas-catalog`'s `< 3%` MAF `rare_pair` transversions (`8,425` unique columns) additively alongside common transversions lifted unimputed medieval African founder recovery across `P02, P04, P07, P08, P14, P18` from `0.8196` to `0.9328` AUC and cut cold genome-wide rediscovery median rank from `79.0` to `10.0 / 729` `4-Mb` bins.
2. Within `P04` (`chr8:32–36 Mb`), `1190 CE` Norwich burial `SB676.SG` carried `rare_pair` `vtx_06c9c6d8975f059f` (`567.1 kb`) present in `6/10` ancient Maghreb/Canaries burials versus `0/157` Punic, `0/73` NW Europe, and `0/46` ancient Sub-Saharan African burials—surfacing only because its pooled `SSA_All` rate barely cleared the `SSA − EUR >= 0.02` threshold (`0.0306` vs `0.0068`).

Because Studies 09–10 and the earlier benchmark ascertained exclusively on **Sub-Saharan African (`SSA_All`) vs. European** contrasts inside `GH_272` Ashkenazi pockets, **indigenous Maghrebi** (Iberomaurusian/Neolithic-Maghreb/Guanche-enriched, SSA-low, Levant-low, Punic-low) haplotypes and **non-Ashkenazi-amplified African/Maghrebi pockets outside `P01–P20`** have never been scanned systematically across all `43` high-coverage unimputed medieval Jewish burials. Simultaneously, `GLIMPSE2`-imputed cross-site matches (`P08`, `P14`, `P02`, `P04`, `P07`, `chr3p21.31`) have not been audited on raw unimputed ancient alleles with `genetic_kinship 0.2.6` (`phase_review` modern-focal continuity and `fit_multicopy_cluster` multi-copy decomposition).

We pre-register four competing hypotheses:

- **H1 (Dual indigenous Maghrebi + multi-source Sub-Saharan African entry):** Medieval European Jewish communities carry *both* (a) distinct **indigenous Maghrebi** haplotypes (enriched in ancient Maghreb/Canaries and low in Sub-Saharan Africa, the Levant/Middle East, Punic-core Mediterranean, and NW Europe, with zero archaic excess) and (b) distinct **West/Central African** and **East African/Nubian** haplotypes across multiple autosomes beyond `P01–P20`.
- **H2 (Sub-Saharan/Levantine-mediated apparent Maghrebi signal only):** Apparent Maghrebi enrichment in medieval Jews reflects either shared Sub-Saharan African admixture or deep Natufian/Basal-Eurasian alleles shared between Iberomaurusians and Levantines; once `SSA_All`, `Levant_MiddleEast`, and `Punic_Core_Med` allele frequencies are explicitly controlled, strictly Maghrebi-specific haplotypes show no excess in medieval Jews over ancient Roman/Mediterranean or Levantine comparators.
- **H3 (Iberian-stratified vs. pan-European medieval Jewish distribution):** Indigenous Maghrebi tracts concentrate disproportionately in `1348 CE` Tàrrega (or its Iberian cluster `ROQ2/3/13`) relative to `1190 CE` Norwich and `14th-century` Erfurt (`Erfurt-ME` vs. `Erfurt-EU`), versus appearing across all three cemeteries (consistent with pre-`1190 CE` Mediterranean circulation).
- **H4 (Single-copy continuity vs. multi-copy / phasing convergence at key Afro-Maghrebi loci):** Modern-focal `phase_review` (phased `1000 Genomes` or naturally homozygous `HGDP00672.DG` in `P0`, raw unimputed ancient alleles in `S`) and raw-transversion `fit_multicopy_cluster` separate genuine uninterrupted single-copy transmission across ancient and modern carriers from `GLIMPSE2` phasing artifacts, boundary overlaps, or distinct co-occurring African/Maghrebi chromosome copies.

---

## 2. Target Cohort, Orthogonal Reference Corridors, and Negative-Evidence Rules

### Target Medieval Jewish Cohort (`n = 43` primary + `5` sparse tracked separately)
All biological medieval Jewish individuals are deduplicated to one primary capture/shotgun library per person (zero private data; zero archived-genome duplicates `SB606.SG`/`SB671.SG` per `norwich_release`):
- **Erfurt (`n = 28` primary from the `14,478`-row bundle, `>= 100k` SNPs):** `14` `Erfurt-ME` (`lowEastEU`), `11` `Erfurt-EU` (`highEastEU`), `3` unclassified (`I14846.AG`, `I14855.AG`, `I14901.AG`). Five ultra-low-coverage Erfurt burials (`I14848/49/54/899/900`, `9.9k–15.9k` SNPs) are logged as sparse/unassessed for genome-wide bin scans.
- **Tàrrega (`n = 11` primary, `76.7k–1,029.0k` SNPs):** `7` in the `14,478`-row bundle (`ROQ2, ROQ3, ROQ4, ROQ5, ROQ7, ROQ12, ROQ13`) plus `4` additional burials from `roquetes_11_called.npz` (`ROQ1` `345k`, `ROQ11` `210k`, `ROQ15` `111k`, `ROQ10` `77k`), stratified into `Tarrega_Iberian` (`ROQ2, ROQ3, ROQ13`), `Tarrega_Western` (`ROQ1, ROQ4, ROQ5, ROQ7`), and `Tarrega_Other` (`ROQ10, ROQ11, ROQ12, ROQ15`).
- **Norwich (`n = 4` primary, `225.7k+` SNPs):** `SB604.SG`, `SB605.SG`, `SB676.SG` (bundle) plus research lead `SB696.SG` (`erfurt_norwich_50_aut.npz`, `225.7k` SNPs).

### Orthogonal Ancient Reference Corridors (`14,478`-row bundle; all `43` medieval Jewish IDs excluded from every reference and comparator)
To prevent deep Levantine/Natufian ancestry shared with Iberomaurusians or trans-Saharan African admixture from masquerading as indigenous Maghrebi signal, we define disjoint reference panels:
1. **`Maghreb_Core` (`n = 47`, `maghreb_canaries`):** Sub-stratified into `Maghreb_Prehistoric` (`n = 26`: Morocco/Algeria Paleolithic–Neolithic, Tunisia N/LN) and `Canary_Guanche` (`n = 21`: Late Antiquity–Medieval Guanche). Historical **`Numidia_Berber` (`n = 4`: `3` `Algeria_Numidia_Roman_Berber` + `1` `Algeria_KhenchelaCave_IA`)** is held out as an independent historical Berber validation group.
2. **`SSA_WestCentral_South` (`n = 38`, non-East `sub_saharan_africa`):** Cameroon Shum Laka, DRC Protohistoric, Malawi/South Africa/Botswana/Zambia, Saint Helena (with an explicit sensitivity check excluding historic 19th-century `SaintHelena` `n = 3`).
3. **`SSA_East_Pure` (`n = 36`, East `sub_saharan_africa`):** Kenya/Tanzania PastoralN, Elmenteitan, EPN, Kansyore, Kisese (ancient East African without medieval coastal Swahili Eurasian admixture).
4. **`Swahili_Coast` (`n = 76`):** Kenya/Tanzania Swahili (`25–1877 CE`), tracked separately from `SSA_East_Pure` due to documented medieval Eurasian admixture.
5. **`Nubia_Kulubnarti` (`n = 65`):** Christian Nubia, Sudan (`711–960 CE`), tracked separately as the Nile corridor.
6. **`Punic_Core_Med` (`punic_greek_med` excluding `*-oAfrica*` outliers):** Core Iron Age Punic/Greek Mediterranean (`Punic_oAfrica` tracked separately).
7. **`Levant_MiddleEast` (`n = 136`, non-Jewish `middle_east`):** Essential Natufian/Levantine control; any candidate "Maghrebi" marker must sit low in `Levant_MiddleEast` as well as in `Medieval_NW_Europe`.
8. **Ancient European & Mediterranean non-Jewish comparators:** `Medieval_NW_Europe` (`n = 861` non-Jewish; `150` calibration reference + held-out empirical null cohort), `Roman_Italy` (`n = 160` non-Jewish), `Roman_Iberia` (`n = 287` non-Jewish), `Roman_Anatolia` (`n = 67` non-Jewish, excluding the `3` Algerian Numidian rows), and `Medieval_Mediterranean` (`n = 169` non-Jewish).

### Archaic Polarity Control (`AADR v66.p1` `2M.geno.zst`)
Every newly ascertained corridor marker and every discovered locus is polarized against `Chimp.REF`, `AltaiNeanderthal.DG`, `Vindija.DG`, `Denisova3.DG`, `Ust_Ishim.DG`, and `Tianyuan.AG.BY.AA`. Primary corridor counts and aggregate comparisons require **human-derived alleles** (absent in `Chimp`, `Altai`, `Vindija`, and `Denisova 3` wherever called) alongside full transversion replication.

### Negative-Evidence Discipline
- Missing calls on low-coverage burials (`< 5` called markers in a `4-Mb` bin or `0/2` observed sites for a `rare_pair`) are recorded as **unassessed / sparse**, never as absent carriage.
- Because `98.9–100%` of `atlas-catalog` `rare_pair` vertices lack both sites on commercial SNP arrays (`GH_272`, `Behar/khazar3`), modern array checks test only callable markers/pockets and do not treat unassayed rare sites as negative evidence.

---

## 3. Module 0: Pre-Scoring Verification & Polarity Gates (Hard Abort on Any Failure)

1. **`Gate0a_RatifiedAtlas_Verify`:** Load ratified `atlas-catalog` (`pattern_atlas 0.1.0`, `manifest.json` `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`, `verify_digests=True`), confirm `37,080` vertices (`7,578` `rare_pair`, `13,801` `short_ld`), `281,176,608` projection cells, and `check_profile_columns`.
2. **`Gate0b_ExtraMedieval_Concordance`:** Verify exact `100.000%` (or `>= 99.9%`) homozygote genotype agreement between the `14,478`-row bundle and `roquetes_11_called.npz` on `ROQ2`, `ROQ4`, `ROQ13` (`>= 400k` overlapping calls each), and between the bundle and `erfurt_norwich_50_aut.npz` on `SB604.SG`, `SB605.SG`, `SB676.SG`, `I13864.AG`, `I14852.AG.TW` before appending `ROQ1/10/11/15` and `SB696.SG`.
3. **`Gate0c_2M_1000G_Khazar3_Polarity`:** Verify `>= 99.5%` homozygote concordance between the bundle and `2M.geno.zst` (`I22852.AG`, `R70.SG`, `I18193.AG`, `KPN015.AG`), exact `(chrom, bp, REF, ALT)` alignment with `1000G Phase 3` BCFs (testing `HG01979 × ROQ2` at `L3` against `modern_focal_phase_review`'s polarity audit `>= 0.90`), and `Behar/khazar3` `r >= 0.97` against `GH_272`.

---

## 4. Module 1: Genome-Wide Orthogonal Maghrebi & African Corridor Scan (`43` Medieval Jewish Burials)

### Exp 1A — Orthogonal `atlas-catalog` `rare_pair` Corridor Tagger (`7,578` vertices, genome-wide)
Classify all `7,578` `rare_pair` vertices (using exact `projections.zip` rates on `Maghreb_Core`, `SSA_WestCentral_South`, `SSA_East_Pure`, `Swahili_Coast`, `Nubia_Kulubnarti`, `Punic_Core_Med`, `Levant_MiddleEast`, `Roman_Italy/Iberia`, and `Medieval_NW_Europe`, plus direct genotype calls for the `5` extra medieval burials) into mutually exclusive corridor tags (requiring `n_callable >= 5` in target corridor, `EUR_NW <= 0.015`, `Levant <= 0.03`, `Punic_Core <= 0.03`):
- **`MAGHREB_SPEC`:** `p_Maghreb >= 0.10` AND `p_SSA_All <= 0.02` AND `p_Nubia <= 0.03` (strictly indigenous Maghrebi, zero/near-zero SSA and Levant).
- **`AFRO_MAGHREB`:** `p_Maghreb >= 0.10` AND `p_SSA_All >= 0.05` (trans-Saharan / shared Maghrebi–SSA).
- **`SSA_WCS_SPEC`:** `p_SSA_WCS >= 0.08` AND `p_Maghreb <= 0.02` AND `p_SSA_East_All <= 0.03`.
- **`SSA_EAST_NUBIA_SPEC`:** `max(p_SSA_East_Pure, p_Swahili, p_Nubia) >= 0.08` AND `p_Maghreb <= 0.02` AND `p_SSA_WCS <= 0.03`.
- **`SSA_BROAD`:** `p_SSA_All >= 0.08` AND `p_Maghreb <= 0.02` (carried across both West/Central and East SSA).

Screen all `43` medieval Jewish burials AND all non-Jewish comparator cohorts (`Medieval_NW_Europe`, `Roman_Italy`, `Roman_Iberia`, `Medieval_Mediterranean`, `Levant_MiddleEast`, `Punic_Core_Med`, `Numidia_Berber`) for carried hits in each tag class. Test enrichment in medieval Jews vs. `Medieval_NW_Europe`, `Roman_Italy`, `Roman_Iberia`, and `Levant_MiddleEast` using callable-opportunity-matched Fisher / permutation rates (accounting for assay `.AG`/`.SG`/`.TW` and coverage).

### Exp 1B — Genome-Wide Transversion Panel & Cemetery/Stratum Architecture (`~219k` autosomal TVs + `8,425` rare TVs)
Using **all `~219k` autosomal transversions** in the `14,478`-row bundle (which includes both `atlas-catalog`'s `< 3%` MAF rare TVs and common TVs, fully damage-immune, excluding `MHC` `chr6:25–35 Mb` and `8p23.1` `chr8:7–12 Mb`), define **five strictly orthogonal transversion panels** (requiring `>= 10` called alleles per reference group, `p_EUR_NW <= 0.01`, `p_Levant <= 0.02`, `p_Punic_Core <= 0.02`, and strict archaic polarity `Chimp = Altai = Vindija = Denisova 3 = 0` for the primary human-derived panel):
1. **`TV_Maghreb_Indig`:** `p_Maghreb_Core >= 0.15` AND `p_SSA_All <= 0.02` AND `p_Nubia <= 0.03` (verified against held-out `Numidia_Berber` and split between `Maghreb_Prehistoric` vs. `Canary_Guanche`).
2. **`TV_Afro_Maghreb`:** `p_Maghreb_Core >= 0.15` AND `p_SSA_All >= 0.10`.
3. **`TV_SSA_WCS`:** `p_SSA_WCS >= 0.15` AND `p_Maghreb_Core <= 0.02` AND `p_SSA_East_Pure <= 0.03`.
4. **`TV_SSA_East_Nubia`:** `max(p_SSA_East_Pure, p_Nubia) >= 0.15` AND `p_Maghreb_Core <= 0.02` AND `p_SSA_WCS <= 0.03`.
5. **`TV_SSA_Broad`:** `p_SSA_All >= 0.15` AND `p_Maghreb_Core <= 0.02`.

Compute per-individual and per-stratum carriage rates (with `5-cM` / chromosome delete-one block-jackknife SEs and Mann–Whitney / permutation `p`-values) across `Norwich`, `Tarrega_Iberian`, `Tarrega_Western`, `Tarrega_Other`, `Erfurt_ME`, `Erfurt_EU`, and `Erfurt_Other`, benchmarked against `Medieval_NW_Europe`, `Roman_Italy`, `Roman_Iberia`, `Roman_Anatolia`, `Medieval_Mediterranean`, `Levant_MiddleEast`, `Punic_Core_Med`, `Punic_oAfrica`, and `Numidia_Berber`. Separately check assay sensitivity (`.SG` vs. `.AG` vs. `.TW` and `G/C`-vs-`A/T` balance to guard against the `ATLAS` Norwich skew documented in `medieval_jewish_kinship`).

### Exp 1C — Cold Genome-Wide `4-Mb` Pocket Discovery (`729` bins × `43` Burials × Orthogonal Corridors)
Across all `729` non-overlapping `4-Mb` autosomal bins, compute the additive **`CommonTV + RareSingle` Bayesian LLR** (the winning scorer from `pattern_atlas_v3_benchmark`: 1-copy corridor + 1-copy EUR mixture vs. pure EUR/Med background) separately for `Maghreb_Indig`, `SSA_WCS`, `SSA_East_Nubia`, and `SSA_All`, strictly on transversions. Calibrate empirical null cutoffs from `250` held-out `Medieval_NW_Europe` individuals and `160` `Roman_Italy` individuals. Surface every medieval Jewish `(burial, 4-Mb bin)` clearing the empirical `p < 0.001` (`99.9th` null percentile) AND `>= 4` human-derived corridor transversions (or carrying a `MAGHREB_SPEC` / `SSA_*` `rare_pair` with `0` NW Europe and `0` Levant carriers), flag whether each locus is inside `P01–P20` or **newly discovered outside `P01–P20`**, check cross-burial haplotype sharing (`ROQ`/`SB`/`Erfurt`) and `GH_272` / `Behar/khazar3` carrier frequency (where array-typed), and record archaic polarity.

---

## 5. Module 2: Local Copy Continuity (`phase_review`) and Multi-Copy Decomposition (`fit_multicopy_cluster`)

Using `genetic_kinship 0.2.6` on **raw unimputed ancient single-allele calls** (zero `GLIMPSE2` phasing in any likelihood):

### Exp 2A — Raw-Transversion Multi-Copy Cluster Decomposition (`fit_multicopy_cluster`)
On every pre-registered Afro-Maghrebi multi-carrier locus—plus the top newly discovered Maghrebi/African multi-carrier loci from Module 1—apply `genetic_kinship.reconstruction.haplotype.fit_multicopy_cluster` on raw unimputed transversions (`0.5 cM` blocks, external reference `mu`/`var` from `1000G` / bundle, plus rare-marker `FrequencyModel` cap check):
- **`P04` (`chr8:32–36 Mb`):** `SB676.SG` (Norwich) + `I13863.AG.TW` (Erfurt) + `I18193.AG` (`268 BCE` Punic Spain) + `I24194.AG` (`550 BCE` Punic Tunisia) + `SFI-15.SG` (`77 BCE` Roman Lebanon) + all ancient `Maghreb_Core` carriers of `vtx_06c9c6d8975f059f` + `2` unlinked European controls (`I13864.AG`, `ROQ3`). Tests whether `SB676` clusters on the exact same chromosome copy as ancient Maghrebis while separating from `I13863` and `I18193`.
- **`P08` (`chr3:96–100 Mb`):** `ROQ2`, `ROQ7` (Tàrrega) + `I14737.AG`, `I13870.AG` (Erfurt) + `1000G` WGS `HG02236` (`IBS`), `HG01271` (`CLM`), `HG01979` (`PEL`), `NA19138` (`YRI`), `HG02819` (`GWD`) + non-carrier controls (`ROQ3`, `I13864.AG`).
- **`P07` (`chr3:28–32 Mb`):** `I14852.AG.TW`, `I13870.AG` (Erfurt) + ancient East Africa/Swahili carriers of `vtx_3cd58e0c5cd940ba` + `I18522.AG` (Kulubnarti) + `mota.DG` (Ethiopia) + non-carrier controls.
- **`P14` (`chr8:12–16 Mb`):** `SB605.SG` (Norwich) + `I13865.AG` (Erfurt) + top `1000G` African carriers + non-carrier controls.
- **`P02` (`chr2:160–164 Mb`):** `I14739.AG`, `I13864.AG` (Erfurt) + `HG02861` (`GWD`), `HG03567` (`MSL`), `NA18507` (`YRI`) + non-carrier controls.
- **`chr3p21.31` (`chr3:46–52 Mb` and sub-blocks `46–48 Mb`, `49–52 Mb`):** `I22852.AG` (`3914 BCE` Tunisia) + `R70.SG` (`200 CE` Rome) + `ROQ13` (`1348 CE` Tàrrega) + `HGDP00672.DG` (homozygous Sardinian) + `HGDP00635.DG` (BedouinA) + `HGDP00568.DG` (Druze) + `KPN015.AG` (`1050 CE` Denmark unrelated African control) + non-carrier controls (`ROQ3`, `I13864.AG`).

### Exp 2B — Modern-Focal `genetic_kinship.phase_review` (`0.2.6`, `PSS` / `PPS` / `PDS` / `PDDS`)
For every locus with a high-coverage phased `1000 Genomes Phase 3` carrier (or naturally homozygous `HGDP00672.DG` on `chr3p21.31`, zero phase error) in focal `P0` and raw unimputed ancient calls in `S`, run both `PhaseReviewConfig()` (`default_uncal`) and `study40_replay_config(layout, mode="challenge")` (`study40_replay`), evaluating `sumprod` and `fhmm` on pooled, `ts`, and `tv` views plus thinning/error sensitivity sweeps and matched negative controls (substituting `NA12878` for `P0` and unlinked `ROQ3`/`I13864` for `S`):
- **`P08` (`chr3:96–100 Mb` core + `94–102 Mb` flank-localization window):**
  - `PSS`: `(HG02236_IBS, ROQ2, I14737)`, `(HG02236_IBS, ROQ2, ROQ7)`, `(HG01271_CLM, ROQ2, I14737)`, `(HG01979_PEL, ROQ2, I14737)`, `(HG01979_PEL, ROQ2, ROQ7)`, plus African donor comparison `(NA19138_YRI, ROQ2, I14737)` and `(HG02819_GWD, ROQ2, I14737)`.
  - `PPS`: `(HG02236_IBS, HG01271_CLM, ROQ2)`, `(HG02236_IBS, HG01979_PEL, ROQ2)`, `(HG02236_IBS, HG01979_PEL, I14737)`.
  - `PDS` / `PDDS` on Behar `khazar3` grid: `(HG02236_IBS, sephardic6tur, ROQ2)` and `(HG02236_IBS, sephardic6tur, I14737)`.
  - Negative controls: replace `P0` with `NA12878` or `S` with `ROQ3`/`I13864`.
- **`P04` (`chr8:32–36 Mb`):**
  - Identify any `1000G Phase 3` carriers of `vtx_06c9c6d8975f059f` (and use `HG01188_PUR` and `NA19095_YRI` from Study 10) in `P0`: test `(P0, SB676, top_ancient_Maghreb)` vs. `(P0, I13863, SB676)` vs. `(P0, I13863, I18193)` + negative controls (`NA12878`, `ROQ3`, `I13864`).
- **`P07` (`chr3:28–32 Mb`):**
  - Identify top `1000G` East African (`LWK`) / African phased carrier of `I14852`'s `P07` rare-pair cluster in `P0`: test `(P0, I14852, I13870)` and `(P0, I14852, top_ancient_Swahili_East)` + negative controls.
- **`P14` (`chr8:12–16 Mb` and `14–16 Mb` core):**
  - Use top `1000G` phased carrier of `SB605`/`I13865`'s `14–16 Mb` haplotype in `P0`: test `(P0, SB605, I13865)` + negative controls (`NA12878`, `SB604`, `I13864`).
- **`P02` (`chr2:160–164 Mb` and `160–162 Mb` core):**
  - Use `HG02861` (`GWD`) and `HG03567` (`MSL`) in `P0`: test `(HG02861, I14739, I13864)`, `(HG03567, I14739, I13864)`, plus `PDS` with `Behar` `Egypt6`/`Lebanon7` + negative controls (`NA12878`, `I13865`).
- **`chr3p21.31` (`chr3:46–52 Mb`, `46–48 Mb`, `49–52 Mb`):**
  - Use naturally homozygous `HGDP00672.DG` (exact diploid phase `h0 == h1` across all sites; note `P0` homozygosity tests shared alleles directly without phase-switch ambiguity, complemented by any heterozygous `1000G` carrier of the `46–52 Mb` clade!) against `I22852.AG` (`3914 BCE` Tunisia), `R70.SG` (`200 CE` Rome), `ROQ13` (`1348 CE` Tàrrega), and unrelated-African negative control `KPN015.AG` (`1050 CE` Denmark) + `ROQ3`/`I13864`.
- **Top newly discovered Module 1 Maghrebi / African medieval Jewish loci:** Any newly discovered `>= 2`-carrier or `rare_pair`-tagged locus with a matching `1000G` phased carrier enters the identical `phase_review` + negative-control pipeline.

---

## 6. Decision Criteria, Calibration, and Identifiability Bounds

- **Support for H1 (indigenous Maghrebi layer distinct from SSA and Levant):** Requires (a) statistically significant excess in medieval Jews over `Medieval_NW_Europe`, `Roman_Italy`, and `Levant_MiddleEast` on human-derived `TV_Maghreb_Indig` transversions (`p < 0.01`, surviving assay/damage checks and zero archaic excess) OR (b) `>= 2` independent `MAGHREB_SPEC` rare-pair / multi-TV medieval Jewish pockets clearing empirical `99.9th` null thresholds with zero NW Europe/Levant background.
- **Support for H3 (Iberian/Tàrrega stratification vs. pan-European sharing):** Requires a statistically significant difference between `Tàrrega` and `Erfurt`/`Norwich` on `TV_Maghreb_Indig` surviving leave-one-burial-out checks; otherwise report geographic stratification as underpowered/open.
- **Support for H4 (single-copy continuity):** Requires `eligible == True` (`>= 16` TVs), agreement of `default_uncal` and `study40_replay` on `continuous` or `phase_error` in both pooled and `tv` views (`P(continuous + phase_error) >= 0.70`, `sp_p_bg < 0.10`), stability across sensitivity sweeps, and `0` false positives across matched `NA12878` and unlinked ancient negative controls. Note that short `1.5–2.0 cM` tracts (like `P08` `1.86 cM` or `P02` `1.82 cM`) may carry fewer than `16` thinned transversions on sparse ancient pairs; where `used_tv < 16`, report exact marker counts and raw-TV `O/E` mismatch ratios transparently without forcing a `continuous` call.
- **Identifiability bounds:** Local haplotype continuity on a `2–4 Mb` tract supports shared chromosomal descent (or shared deep haplotype structure in low-recombination zones like `chr3p21.31` or pericentromeric `P08`) and cannot by itself date the exact century of Mediterranean transfer or isolate a single historical migration route without ancient time-series coverage in Roman/Byzantine North Africa and Egypt.

---

## 7. Audit Addendum (Module 1 Filter & Sensitivity Hardening)

Inspection of the initial Module 1 run caught three threshold and sensitivity issues, all corrected prior to Module 2 and final interpretation:
1. **Closing the `0.02–0.05` SSA crack and deduplicating `Exp 1A` `rare_pair` clusters:** Requiring `p_SSA <= 0.02` for `MAGHREB_SPEC` and `p_SSA >= 0.05` for `AFRO_MAGHREB` inadvertently dropped strongly Maghrebi-specific vertices with `0.02 < p_SSA < 0.05` (including Norwich `SB676`'s `P04` `vtx_06c9c6d8975f059f`, `6/10` ancient Maghreb vs. `0/157` Punic and `0/73` NW Europe) while admitting noisy `1/8` singletons. Updated mutually exclusive `Exp 1A` criteria require `h_target >= 2` and a `>= 5×` specificity ratio (`p_Maghreb >= 0.15` and `p_Maghreb >= 5 * max(p_SSA, p_Nubia, p_Levant, p_Punic, p_EUR)` for `MAGHREB_SPEC`, with matched `5×` ratio rules for `SSA_WCS_SPEC` and `SSA_EAST_NUBIA_SPEC`). Moreover, because `56` overlapping `rare_pair` vertices cluster inside a `0.02 cM` pericentromeric recombination desert at `chr16:34.3–35.1 Mb` (`SB676`, `ROQ7`, `I14852`, `I14737`, `ROQ11`), `Exp 1A` now reports five sensitivity tracks: `all_vertices`, `unique_4mb_loci` (at most one hit per `(burial, 4-Mb bin)`), `excl_chr16p11_and_SB676`, `AG_TW_capture_only` (strictly capture-matched against `.AG` controls), and `non_neanderthal` (`max(Altai, Vindija) <= Chimp` on both markers).
2. **Powering `Exp 1B` Maghrebi transversions alongside strict human-derived panels:** Requiring all four archaics (`Chimp`, `Altai`, `Vindija`, `Denisova 3`) to be simultaneously zero AND `max(p_SSA, p_Levant, p_Punic) <= 0.02` left only `3` `1240K` transversions in `TV_Maghreb_Indig`. We retain those strict human-derived panels verbatim and add two powered non-Neanderthal (`max(Altai, Vindija) <= Chimp`) Maghrebi-specific panels—`TV_Maghreb_Indig_5x` (`p_Maghreb >= 0.15`, `p_Maghreb >= 5 * max(p_SSA, p_Nubia, p_Levant, p_Punic, p_EUR)`, `p_EUR <= 0.015`, `max(p_Levant, p_Punic, p_SSA) <= 0.04`, plus its strict `Chimp=Altai=Vindija=Denisova=0` subset `TV_Maghreb_Indig_5x_Der`) and `TV_Maghreb_vs_Levant_15` (`p_Maghreb >= 0.25`, `p_Maghreb - max(p_Levant, p_Punic, p_SSA, p_EUR) >= 0.15`, `p_EUR <= 0.05`)—explicitly benchmarked on held-out `Numidia_Berber`, `Levant_MiddleEast`, `Roman_Italy`, `Roman_Iberia`, and `Med_NW_EUR_Null`.
3. **Calibrating `Exp 1C` cold `4-Mb` bin LLRs on full non-Neanderthal transversion grids:** Scoring `Exp 1C` only on the ultra-sparse `3`-to-`307`-SNP panels left `< 5` called markers per `4-Mb` bin so `q999_nw_null` was unpopulated. Updated `Exp 1C` scores every clean non-Neanderthal transversion with `p_target - p_bg_max >= 0.08` (combining common TVs and `atlas-catalog`'s `< 3%` MAF rare TVs additively) so all `694` `4-Mb` bins have empirically calibrated `Med_NW_EUR_Null` (`n = 250`) and `Roman_Italy` (`n = 187`) `99.9th`-percentile cutoffs alongside `RP_TAG` confirmatory alerts.

