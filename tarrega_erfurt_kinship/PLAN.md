# Research Plan: Within-Cohort Standing of `ROQ7` and `I14852` and Related Medieval Jewish Studies

## 1. Scientific Context and Anchor Signals

Cross-site kinship screening across the three dated medieval European Jewish ancient-DNA assemblages—1190 CE Norwich (Brace et al. 2022), 14th-century Erfurt (Waldman et al. 2022; Akbari et al. 2026), and July 1348 CE Tàrrega (`Les Roquetes`, Pallarès-Viña et al. 2026)—identified one isolated close relative pair buried 1,100 km apart:

- **`ROQ7` (Tàrrega, Catalonia, Spain):** Adult male killed in the July 1348 CE Black Death pogrom (`411,160` AADR 2M autosomal SNPs, `1.37×` non-redundant depth, Y-DNA `E2a` / `E-FT424100`, mtDNA `R0a4`, male `chrX` contamination `< 0.5%`).
- **`I14852` (Erfurt, Thuringia, Germany):** Older female from grave 41 of the Ackerhof Jewish cemetery (`60+` years at death, `Erfurt-ME` / `Germany_Medieval_Jewish-lowEastEU`, `1,163,815` merged SNPs across Harvard 2022 Agilent `I14852.AG` and 2026 Twist `I14852.TW`, mtDNA `H6a1a1a`, `0 cM` of `> 20 cM` ROH).

Autosomal sharing (`~1,200–1,360 cM` of IBD1 across five `91–138 cM` recombination-bounded blocks, zero IBD2, replicated across both `I14852.AG` and `I14852.TW`), zero `chrX` IBD, and `13` fixed rCRS mtDNA differences indicate an apparent paternal-line second-degree relative pair (`I14852` as paternal grandmother, paternal aunt, or paternal half-sister to `ROQ7`, near the upper boundary with paternal third-degree relatedness).

Preliminary inspection of existing metadata and summary audits already surfaces mirror-image features distinguishing each individual inside their own burial assemblage:
1. **In Tàrrega (`ROQ7`):** Highest individual point estimate and all-SNP `Z`-score on leave-one-out `f4(CEU, ROQ; Erfurt-EU, Erfurt-ME)` after excluding `I14852` (`all_f4 = +0.000817, Z = +4.52`; `tv_f4 = +0.001168, Z = +3.27`), zero `>= 4 cM` IBD relatives inside the Tàrrega mass grave, elevated raw IBD sharing with `272` modern Eastern Ashkenazi controls relative to higher-coverage peers `ROQ5` and `ROQ13`, and rare Y-DNA `E2a`.
2. **In Erfurt (`I14852`):** Oldest individual among all `33` Erfurt burials (`60+` years), singleton mtDNA `H6a1a1a` (`1/33`), zero within-Erfurt relatives down to the `3rd–4th`-degree background cluster (`0 / 41` flagged within-Erfurt pairs), zero `> 20 cM` ROH, and roughly half the total Eastern Ashkenazi IBD sharing (`6.04 cM/AJ`) of coverage-matched `Erfurt-ME` peer `I13867` (`11.72 cM/AJ`) and several lower-coverage `Erfurt-ME` burials (`9.97–12.20 cM/AJ`).

This research plan specifies a systematic, pre-registered sequence of public-data studies to resolve how `ROQ7` and `I14852` stand individually within their cohorts, clarify direction of movement and bottleneck history, sharpen the kinship inference on raw BAMs, and test internal population substructure inside 1348 CE Tàrrega.

---

## 2. Core Questions and Competing Hypotheses

We evaluate four primary demographic hypotheses for the `ROQ7` ↔ `I14852` link and its cohort context:

- **`H1` — Shared third-origin diaspora split (e.g., 1306 CE French Jewish refugees):** Both branches derived from an intermediate Western/Franco-Mediterranean Jewish population that dispersed northeast toward Thuringia/Erfurt and south into Catalonia within one to two generations.
- **`H2` — North-to-south migration (`Erfurt-ME` / Franco-German branch into Tàrrega):** `I14852` belongs to the core `Erfurt-ME` community, and `ROQ7` (or his father) moved south into Catalonia.
  - **`H2a` (Intact migrant family):** Both of `ROQ7`'s parents belonged to the bottlenecked `Erfurt-ME` / Franco-Ashkenazi pool.
  - **`H2b` (Cross-regional marriage):** `ROQ7`'s father came from `I14852`'s `Erfurt-ME`/French lineage and married a local Catalan/Mediterranean Jewish mother (producing an outbred child with suppressed founder ROH alongside paternal `Erfurt-ME` shift).
- **`H3` — South-to-north migration (Catalan/Iberian branch into Erfurt):** `ROQ7` represents typical local Tàrrega ancestry, and `I14852` (or her parents) originated in Catalonia/Iberia and migrated northeast to Erfurt.
- **`H4` — Continuous interconnected Western/Mediterranean network with Tàrrega substructure:** Both individuals reflect a wider pan-Western-Mediterranean Jewish continuum; inside Tàrrega itself, `ROQ4`, `ROQ7`, and `ROQ5` form a northern / `Erfurt-ME`-shifted stratum (consistent with documented post-1306 French Jewish settlement in Catalonia) alongside a more Iberian/Maghrebi-shifted stratum (`ROQ2`, `ROQ3`, `ROQ13`).

### Diagnostic Prediction Matrix

| Hypothesis | `ROQ7` vs. Tàrrega (`f4`, PCA, `P0`) | `I14852` vs. `Erfurt-ME` (`f4`, PCA, `P0`) | Downsampled `272`-AJ IBD | `4–20 cM` `hapROH` |
| :--- | :--- | :--- | :--- | :--- |
| **`H1` (Third-origin split)** | Shifted toward `Erfurt-ME` / lower Iberian pull; peripheral `P0` | Shifted toward Tàrrega / Sephardi-Iberian; peripheral `P0` | `ROQ7` elevated in Tàrrega; `I14852` reduced in `Erfurt-ME` | Moderate/intermediate in both (or lower than core `Erfurt-ME`) |
| **`H2a` (Intact north → south)** | Strong `Erfurt-ME` / Ashkenazi outlier; peripheral `P0` | Typical core `Erfurt-ME` | `ROQ7` highest/near-top in Tàrrega; `I14852` typical `Erfurt-ME` | High `Erfurt-ME`-like ROH in both `I14852` and `ROQ7` |
| **`H2b` (Paternal north + maternal local)** | Intermediate / `Erfurt-ME`-shifted; moderate local affinity | Typical core `Erfurt-ME` | `ROQ7` moderately elevated; `I14852` typical `Erfurt-ME` | High in `I14852`; **suppressed/low in `ROQ7`** (outbred parents) |
| **`H3` (South → north)** | Typical core Tàrrega | Strong Iberian/Sephardi outlier; peripheral `P0` | `ROQ7` typical Tàrrega; `I14852` sharply lowest in `Erfurt-ME` | Tàrrega-like (lower) ROH in both |
| **`H4` (Tàrrega substructure)** | Clusters with `ROQ4`/`ROQ5` away from `ROQ2`/`ROQ3`/`ROQ13` | Inside Western tail of `Erfurt-ME` | Gradient across Tàrrega matching `Erfurt-ME` `f4` axis | Parallel gradient across Tàrrega subclusters |

---

## 3. Public Input Datasets and Provenance Rules

All studies use strictly public genomic datasets, recorded per study in `outputs/inputs.tsv` with exact byte counts and SHA-256 checksums:

1. **1348 CE Tàrrega (`Les Roquetes`, ENA `PRJEB107193`, Pallarès-Viña et al. 2026):** `21` public FASTQ runs covering `11` individuals (`ROQ1–ROQ5`, `ROQ7`, `ROQ10–ROQ13`, `ROQ15`), called on the `1,145,078` unambiguous autosomal `AADR v66.p1` 2M SNP grid (`5 bp` end-trimmed, `MQ >= 30`, `BQ >= 30`).
2. **14th-Century Erfurt (`AADR v66.p1` + ENA `PRJEB53475`, Waldman et al. 2022; Akbari et al. 2026):** All `33` individuals (`44` library representations including `.AG`, `.TW`, `.AG.TW`, and shotgun `.SG` libraries).
3. **1190 CE Norwich (`AADR v66.p1`, Brace et al. 2022):** All `6` burials (`SB604.SG`, `SB605.SG`, `SB676.SG` high-coverage siblings plus `SB606.SG`, `SB671.SG`, `SB696.SG`).
4. **Ancient & Medieval Comparative Reference Panels (`AADR v66.p1`):** Medieval non-Jewish controls (`UK`, `Germany`, `Italy`, `Spain`, `Hungary`, `Poland`, `Ukraine`, `Lebanon`) and ancient Mediterranean comparators (`Imperial Rome`, `Ancient Iberia`, `Ancient Punic Tunisia`, `Ancient Levant`, `Roman/Byzantine Anatolia`, `Ancient Greece`), plus `AADR v66.p1` `HO`/`2M` modern populations where needed for PCA and `f4`.
5. **Modern Reference & Diaspora Jewish Panels:**
   - `272` unrelated public modern Ashkenazi Jewish controls (Gladstein–Hammer array cohort, `232,939` matched SNPs / `134,042` LD-pruned SNPs).
   - `1000 Genomes` (`CEU`, `TSI`, `IBS`, `GBR`, `FIN`).
   - Behar et al. (2010) `GSE21478` diaspora Jewish and West Eurasian array panel (`Sephardic Jews Europe`, `Sephardic Jews Near East`, `Morocco Jews`, `Ashkenazy Jews`, `Iraq Jews`, `Iranian/Yemen/Georgian/Azerbaijan Jews`, `Spaniards`, `Moroccans`, `Lebanese`, `Syrians`, `Samaritans`, `Lithuanians`, `Russians`, `Romanians`, `Hungarians`, `Cypriots`, `Turks`), plus `AADR v66.p1` `HO` (`Italian_Jew`, `French`, `Sicilian`, `Spanish`, `Ashkenazi_Jew`, `Sephardic_Jew`, `Moroccan_Jew`, `Tunisian_Jew`, `Libyan_Jew`).
6. **Uniparental & Imputation References:** Human reference `hg19`/`GRCh37`, mitochondrial `rCRS` (`NC_012920.1`), `1000 Genomes` phased reference panel (`GLIMPSE2` and `hapROH`).

---

## 4. Planned Study Modules

### Study 1: `01_within_cohort_standing/` — Within-Cohort Genetic Standing of `ROQ7` and `I14852`
**Goal:** Quantify exactly how `ROQ7` stands relative to all 10 other Tàrrega burials and how `I14852` stands relative to all 32 other Erfurt burials across ancestry, centrality, Ashkenazi/diaspora sharing, and PCA space.

1. **Per-individual `f4` ancestry battery (all SNPs + transversions, `5 Mb` weighted block jackknife):**
   - **Cross-site leave-one-out axis:**
     - `f4(CEU, ROQ_i; Erfurt_EU, Erfurt_ME_excl_I14852)` for all `11` Tàrrega individuals.
     - `f4(CEU, Erfurt_i; Erfurt_EU_excl_i, Tarrega_excl_ROQ7)` and `f4(CEU, Erfurt_i; Norwich_1190, Tarrega_excl_ROQ7)` for all `22+` subgroup-assigned Erfurt individuals (and separately for `.AG`, `.TW`, `.AG.TW` libraries of `I14852`, `I13863`, `I14741`, `I14897`).
   - **Regional ancestry axes (for every Tàrrega, Erfurt, and Norwich individual):**
     - Iberian vs. Italian: `f4(CEU, X; Medieval_Italy/TSI, Medieval_Spain/Ancient_Iberia)` and `f4(YRI/Mbuti, X; Imperial_Rome, Ancient_Iberia)`.
     - North African / Punic: `f4(CEU, X; TSI/Imperial_Rome, Ancient_Punic_Tunisia)` and `f4(CEU, X; TSI, Moroccans)`.
     - Ancient Levantine: `f4(CEU, X; TSI, Ancient_Levant)`.
     - Eastern / Central European: `f4(TSI, X; Medieval_Italy, Medieval_Poland)` and `f4(TSI, X; Ancient_Levant, Medieval_Poland)`.
   - **Modern Jewish diaspora symmetry tests (Behar 2010 + AADR `HO`):**
     - `f4(Outgroup, X; Ashkenazi_Jew, Sephardic_Jew)`, `f4(Outgroup, X; Ashkenazi_Jew, Moroccan_Jew)`, `f4(Outgroup, X; Ashkenazi_Jew, Italian_Jew)`, and `f4(Outgroup, X; Sephardic_Jew, Italian_Jew)`.
2. **Within-cemetery and cross-cemetery `P0` centrality matrices:**
   - Compute pairwise `P0_all` and `P0_tv` (`5 Mb` block-jackknife SEs) for every pair inside Tàrrega, inside `Erfurt-ME`, inside `Erfurt-EU`, and across sites.
   - Rank each individual by mean/median `P0_tv` to their own cohort (excluding 1st-degree kin and duplicate libraries) to measure genetic peripherality vs. core membership, and verify technology effects (`.AG` vs. `.TW` vs. `.SG`).
3. **Coverage-downsampled `272`-Ashkenazi IBD calibration:**
   - Downsample all eligible Tàrrega (`>= 345k` 2M SNPs) and Erfurt (`>= 40k` Tier-2 LD SNPs) individuals to matched Tier-2 LD-SNP call counts (e.g., `60,000` and `40,000` called LD SNPs across `5` fixed random seeds) and re-run the calibrated IBD HMM against all `272` modern Ashkenazi controls.
   - Measure exact mean segments/pair, carrier count, and `cM/AJ` with empirical seed SDs, cleanly removing SNP-coverage confounding from the comparison of `I14852` against `Erfurt-ME` and `ROQ7` against Tàrrega.
   - Evaluate whether `ROQ7` and `I14852` also differ in IBD/allele-sharing rates against Behar 2010 modern Sephardic, Moroccan, and Ashkenazi Jewish individuals on overlapping markers.
4. **Projected West Eurasian and Jewish PCA:**
   - Build a clean modern West Eurasian + Jewish PCA basis from public `AADR v66.p1 HO` (and cross-check on Behar 2010) and project all `11` Tàrrega, `33` Erfurt (`44` rows), and `6` Norwich individuals using least-squares/shrinkage projection (`smartpca`-equivalent).
   - Output `PC1–PC10` coordinates, Mahalanobis/Euclidean distances from each cohort centroid, `ROQ7 ↔ I14852` PCA distance relative to all cross-site pairs, and publication-grade vector scatter plots.

---

### Study 2: `02_hap_roh_bottleneck/` — Founder-Bottleneck vs. Cross-Regional Marriage (`hapROH`)
**Goal:** Quantify `4–20 cM` ROH across Tàrrega and Erfurt to distinguish an intact bottlenecked migrant family (`H2a`) from a cross-regional marriage (`H2b`) and test whether `I14852` carries full Ashkenazi-bottleneck ROH.

1. Run `hapROH` (Ringbauer et al. 2021) using the `1000 Genomes` haplotype reference panel on all Tàrrega (`ROQ1–ROQ5`, `ROQ7`, `ROQ13`; `>= 340k` SNPs) and Erfurt individuals (`>= 350k` SNPs, including separate `.AG`, `.TW`, and `.AG.TW` runs for `I14852` to verify coverage stability).
2. Validate Erfurt `hapROH` calls directly against the published Waldman et al. (2022) `4–8 cM`, `8–12 cM`, `12–20 cM`, and `> 20 cM` ROH totals as a positive calibration gate.
3. Compare `ROQ7`'s `4–20 cM` ROH against Tàrrega and `Erfurt-ME` distributions, and `I14852`'s `4–20 cM` ROH against `Erfurt-ME` and `Erfurt-EU` distributions (including effective population size `N_e` estimates per subgroup).

---

### Study 3: `03_diploid_imputation_ancibd/` — Independent BAM-Level Kinship, Breakpoint Sharpening, and Uniparental Refinement
**Goal:** Close the open independent-confirmation tasks noted in the Tàrrega–Erfurt paper and extract maximum pedigree resolution from the raw public alignments.

1. **Official `READv2` and official `KIN` runs** directly on raw public `PRJEB107193` (Tàrrega) and `PRJEB53475` (Erfurt) BAMs across all pairwise comparisons (`ROQ7 × I14852` alongside all within-site and cross-site benchmarks).
2. **Diploid `GLIMPSE2` imputation and phased `ancIBD` (`>= 4–8 cM`):**
   - Impute the `7` high-coverage Tàrrega genomes (`1.34×–5.27×`: `ROQ4`, `ROQ2`, `ROQ3`, `ROQ13`, `ROQ5`, `ROQ7`, `ROQ1`), high-coverage Erfurt BAMs (including `I14852`), and `3` high-coverage Norwich genomes (`SB604`, `SB605`, `SB676`).
   - Run `ancIBD` to obtain exact diploid-phased IBD1/IBD2 segment counts, lengths, and breakpoints for `ROQ7 × I14852`, calibrate background unrelated Tàrrega–Erfurt IBD sharing (`>= 8 cM` and `>= 12 cM`), compute an explicit pedigree degree posterior (`2nd` vs. `3rd` degree under endogamous Jewish background sharing), and map all `>= 8 cM` cross-site IBD ties connecting Tàrrega, Erfurt, and Norwich.
3. **Uniparental fine-mapping:**
   - Direct BAM-level Y-SNP pileup across `ROQ7` (`E2a` / `E-M293` / `E-FT424100` phylogenetic positions, with read-end damage filtering) and other Tàrrega males.
   - Full rCRS mtDNA haplotype verification for `ROQ7` (`R0a4`) and `I14852` (`H6a1a1a` sub-clade check across both Agilent and Twist reads).

---

### Study 4: `04_tarrega_substructure/` — Internal Substructure of 1348 CE Tàrrega and Broader Medieval Mediterranean Context
**Goal:** Determine whether 1348 CE Tàrrega mirrors Erfurt's internal substructure (`Erfurt-ME` vs. `Erfurt-EU`), testing for a northern/Franco-Mediterranean stratum (`ROQ4`, `ROQ7`, `ROQ5`) alongside a local Iberian/Maghrebi-shifted stratum (`ROQ2`, `ROQ3`, `ROQ13`).

1. **Within-Tàrrega clustering and `qpAdm` / mixture modeling:** Test pairwise symmetry `f4(Outgroup, Pop; ROQ_i, ROQ_j)` across all high-coverage Tàrrega individuals on Iberian, North African, Italian, Levantine, `Erfurt-ME`, `Erfurt-EU`, and Norwich references, followed by formal `qpAdm` two- and three-way models (Levantine + Imperial Italian + Iberian/North African) per cluster and per high-coverage individual.
2. **2025–2026 medieval Iberian and Mediterranean ancient comparators:** Incorporate metadata-gated and `f4`-screened public cohorts—medieval Valencia / Al-Andalus & Moriscos (`PRJEB65253`, Oteo-García et al. 2025), multi-faith medieval Sicily (Monnereau et al. 2026), and medieval Iberian nuclear alignments (`PRJEB96929`, Carrión et al. 2026)—as population-level `f4`/PCA comparators and targeted cross-site kinship screens.

---

## 5. Controls, Validation Gates, and Identifiability Limits

### Mandatory Controls and Quality Gates
- **Technology & damage invariance:** Every `f4`, `P0`, and PCA conclusion must be reported on both all SNPs and transversions only, and verified across `I14852.AG` (Agilent 2022), `I14852.TW` (Twist 2026), and `I14852.AG.TW` (merged) to rule out capture-technology attraction (`.TW` vs. `.TW` or `.AG` vs. `.SG`).
- **Positive and negative benchmarks:** Retain Erfurt 1st-degree families (`I13869 × I14904`, `I14850 × I14853 × I14898`), Norwich siblings (`SB604 × SB605 × SB676`), `I14852.AG × I14852.TW` technical self-identity, and `>= 20` non-Jewish medieval European controls in every scan.
- **Reproducibility audit (`verify.py`):** Each completed study module includes a standalone `verify.py` checking SHA-256 input manifests, row completeness, zero NaN/inf anomalies, cross-library consistency, and independent spot recomputation of key statistics.

### Known Statistical and Historical Limits
- **Single-genome `f4` power ceiling:** At `411k` SNPs (`ROQ7`) and `747k–1.16M` SNPs (`I14852`), single-individual transversion `f4` standard errors sit around `0.0002–0.0004`. Shifts of `15–20%+` in major ancestry components produce `|Z| >= 2.5–3`; subtle `5–10%` shifts fall below single-statistic significance and require joint evaluation across PCA, downsampled IBD, and `hapROH`.
- **Absence of medieval French Jewish ancient DNA:** Without ancient genomes from medieval France or Provence, autosomal statistics position individuals along the **Iberian/Maghrebi ↔ Mediterranean ↔ `Erfurt-ME` ↔ `Erfurt-EU` / Eastern Ashkenazi** gradient, leaving the specific intermediate town open.
- **Background endogamy in degree inference:** Unrelated Tàrrega–Erfurt pairs carry modest background Jewish sharing (`~10–45 cM`), making diploid `ancIBD` and official `KIN` (Study 3) essential for tightening the `2nd` vs. upper `3rd`-degree posterior beyond pseudo-haploid screening.

---

## 6. Execution Order and Compute Routing

| Study Module | Primary Compute Target | Est. Runtime | Key Deliverables |
| :--- | :--- | :--- | :--- |
| **`01_within_cohort_standing/`** | Laptop (`< 2 GB` RAM) for `f4` / `P0` / downsampled IBD; `geekom` if pulling full `AADR HO` modern PCA scaffold | ~2–5 min | `f4_within_cohort.tsv`, `p0_centrality.tsv`, `downsampled_aj272_ibd.tsv`, `pca_coords.tsv`, figures, `verify.py` |
| **`02_hap_roh_bottleneck/`** | `geekom` (`nice -n 15`, `<= 16` threads) | ~10–15 min | `haproh_tarrega_erfurt.tsv`, Waldman 2022 benchmark table, figures, `verify.py` |
| **`03_diploid_imputation_ancibd/`** | `geekom` (`GLIMPSE2`, `ancIBD`, official `READv2`/`KIN`) | ~1–3 hr | `ancibd_cross_site.tsv`, `kin_readv2_official.tsv`, `roq7_i14852_posterior.tsv`, `uniparental_pileup.tsv`, `verify.py` |
| **`04_tarrega_substructure/`** | `geekom` (`qpAdm` / ENA streaming screen) | ~30–60 min | `tarrega_pairwise_f4.tsv`, `tarrega_qpadm.tsv`, `mediterranean_context.tsv`, `verify.py` |
