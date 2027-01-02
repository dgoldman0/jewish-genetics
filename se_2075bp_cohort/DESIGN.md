# Pre-Registered Study Design: `PRJEB106907` Embargoed `SE` Cohort (`2075/2026 BP`, `n = 27`)

## 1. Scope, Provenance, Ascertainment Framing, and Neutrality Rules

- **Wave 1 focal cohort (`ascertained_initial_27`, open to Wave 2 atlas expansion):** All `27` public individuals listed in [`Akbari-SE-2075BP-ENA.tsv`](Akbari-SE-2075BP-ENA.tsv) from ENA BioProject `PRJEB106907` (first public `2026-03-02`, regional tag `SE`, embargoed archaeological metadata):
  - **Subgroup `I158xx_2075BP` (`n = 17`):** `I15851–I15870` (`16` M, `1` F; `mean_date_BP = 2075`, `~125 BCE`; `14` `.AG.TW` Twist capture + `3` `.AG` 1240K capture; `1.21×–3.72×`).
  - **Subgroup `I224xx_2075BP` (`n = 8`):** `I22422–I22435` (`8` M, `0` F; `mean_date_BP = 2075`, `~125 BCE`; `5` `.AG.TW` + `3` `.AG`; `0.97×–3.26×`).
  - **Subgroup `I223xx_2026BP` (`n = 2`):** `I22378` (`F`, `1.96×`, `.AG.TW`) and `I22381` (`M`, `1.67×`, `.AG.TW`), both `mean_date_BP = 2026` (`~76 BCE`).
  - Total Wave 1 sex ratio: `25` M, `2` F (`24` M, `1` F within the `25`-person `2075 BP` set).
- **Ascertainment boundary & Wave 2 expansion rule:** Wave 1 was pre-selected from `PRJEB106907` using prior exploratory interpretations (`SE` label, `2075/2026 BP` dates, apparent Levantine affinity). Accordingly, Wave 1 is treated as an **open initial seed**, not a closed site or exhaustive biological cohort. Inferences about cohort boundaries, sex-ratio skew (`25M : 2F`), internal diversity, and exclusivity relative to other `PRJEB106907` populations remain explicitly provisional until tested against Wave 2 candidates surfaced by the unbiased full-`PRJEB106907` `1240K` atlas ingestion in `adna-cross-site-kinship` (including any missed kin/IBD neighbors, additional females, adjacent-date burials, or rival `PRJEB106907` Levantine/Eastern Mediterranean comparators). All Stage 1 per-sample caches (`bams/`, `pileups_2m/`, `pileups_1240k/`, `mt/`, `chrY/`, `checkpoints/`) are keyed by `individual_id` so Wave 2 additions can be appended incrementally with explicit `wave` provenance (`wave1_initial_27` vs. `wave2_atlas_unbiased`) without re-running Wave 1.
- **Neutral attribution policy:** Because archaeological site, burial context, and cultural labels are embargoed, all identifiers remain strictly neutral (`I15851`, `SE_2075BP`, `SE_2026BP`). Demonstrated genetic affinity (shared alleles, modeled ancestry proportions, IBD tracts, uniparental subclades) is kept strictly distinct from inferred historical, geographic, or cultural identity throughout.
- **Public data boundary & pinned references:**
  - Reviewed `14,478`-person shared historical genotype bundle (`genetic-networks` release `5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2`, bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`, `1,243,531` GRCh37 `AADR v66.p1` `2M` compatibility markers).
  - Medieval Jewish primary unimputed (`AADR v66.p1` + ENA `PRJEB107193` Tàrrega `11`-person cache + `PRJEB55223` Norwich clean calls) and phased `GLIMPSE2` diploid `ancIBD` HDF5s (`35` primary genomes: `25` Erfurt, `7` Tàrrega, `3` Norwich; plus `ROQ12` / `SB604` QC-stratified checks).
  - Imputed ancient & modern comparator HDF5s (`52_levant_palestinian_mesoscale`: `10` post-0 CE Levant/Arabia/Nubia + `161` modern `.DG` genomes; `43_late_antique_frontier_mtdna`: `8` Late Antique Mediterranean `.SG` genomes; `sidon_erp114192`: `SI-45.SG`).
  - `1000 Genomes Phase 3` GRCh37 reference panel for `GLIMPSE2_phase_avx512`, `hs37d5` FASTA, `hapROH` 1240K reference, `HaploGrep3` (`phylotree-rcrs@17.3`), `yhaplo` + ISOGG/YFull diagnostic chrY SNP pileups.
  - All input accessions, URLs, byte sizes, and SHA-256 checksums are recorded in `outputs/inputs.tsv`.

## 2. Ingestion, Quality Control, and Harmonization Gates

1. **Verified acquisition:** Download `SRA Normalized` (`PRIMARY_ALIGNMENT = True`, lossless unbinned qualities) from NCBI US-East AWS S3 (`free_egress="worldwide"`, verified against NCBI XML MD5 + byte size; automatic ENA plain-HTTP fallback if needed). Preserve the verified `SRA Normalized` archive (`~5.2 GB`) alongside compact derived calls (`2M` pileups, packed `panel.npz`, `GLIMPSE2` `.npz`, `ancIBD` HDF5s, mtDNA/chrY calls) in `shared_public/derived_calls/se_2075bp_prjeb106907/`.
2. **BAM hygiene & QC metrics:**
   - Assert `GRCh37`/`hs37d5` build (`chr1 = 249,250,621` bp).
   - Measure `5'` `C→T` and `3'` `G→A` deamination rates on `chr22` (`MQ >= 30`) per library; apply adaptive terminal BQ masking (`trim_bp = 2` for UDG-half, `7` for non-UDG if `pos2 >= 5%`, `0` if `pos1 <= 1.5%`).
   - Verify genetic sex (`chrX/chr22` and `chrY/chr22` coverage ratios), male `chrX` transversion contamination (`>= 2×` polymorphic sites), and mtDNA coverage/heteroplasmy.
   - Audit `.AG` (`n = 6`) vs `.AG.TW` (`n = 21`) coverage, call rate, transition/transversion ratio, and PCA/allele-frequency batch effects (`f4(SE_AG, SE_TW; Outgroup, Mbuti)`).
3. **Genotype harmonization:**
   - Call pseudohaploid random-read genotypes (seed-fixed `20270101`, `MQ >= 30`, `BQ >= 30`, masked BAMs) and full `ref`/`alt` read counts on all `1,243,531` SNPs of `markers.snp` (`A1`/`A2` polarity verified against `hs37d5.fa`), plus raw pileups on the `1,150,639`-SNP `hapROH`/`ancIBD` 1240K grid.
   - Impute all `27` genomes independently (`1` BAM per invocation, `--threads 1`, `GLIMPSE2_phase_avx512`, `chr1–22` + ploidy-aware `chrX`), retaining per-sample `aut_GP99`, `chr3_GP99`, and polarity-aligned concordance between imputed `GP >= 0.99` homozygotes and raw BAM transversions (gate: `>= 98.5%`, or `>= 97%` if non-UDG).
   - Flag any genome with `aut_GP99 < 0.70` or male `chrX` contamination `>= 5%` for exclusion in strict sensitivity analyses.

## 3. Pre-Registered Analyses, Controls, and Decision Thresholds

### Module A — Internal Structure, Kinship, Shared Haplotypes, ROH, and Uniparentals

- **Duplicate-skeleton & cross-atlas identity audit:** Check `22`-autosome pairwise `p0 / baseline <= 0.65` across all `351` internal pairs and against all `14,478` bundle profiles (`8baa81f0...`) to ensure zero unflagged duplicates or identical twins.
- **Internal kinship & shared haplotypes:**
  - Imputation-free: `Adaptive Kinship 0.5.0` (`main` + independent `tv_only` screen with regional Levantine/EM references), pairwise mismatch `p0` + `Genetic Kinship 0.2.6` (1st–4th degree & multi-person trios for any `>= 3`-person clusters).
  - Diploid imputed: `ancIBD v0.8` (`min_cm = 4.0`, `cutoff_post = 0.99`, `IBD2 = True`) across all `351` pairs (`chr1–22` + `chrX`), plus unphased `GP`-Cotterman IBD1/IBD2 and imputation-free raw-BAM `IBS0` (`>= 2×` sites, all & TV) inside vs. outside every `>= 8 cM` (and top `4–8 cM`) tract.
  - **Promotion gate for close kinship:** Require concordant diploid `ancIBD` (`sum >= 20 cM` or `>= 1` tract `>= 12 cM`), raw-BAM `IBS0` suppression inside tracts, and consistent imputation-free `p0`/`Genetic Kinship` support. Separate recent pedigree relatives (`1st–5th` degree) from background community-level sharing (`4–8 cM` segments across non-kin).
- **Endogamy & ROH:** Run `hapROH` (`>= 4 cM`, `>= 8 cM`, `>= 12 cM`, `>= 20 cM`) on pseudohaploid `1240K` calls AND diploid `GP`-based ROH (`GP >= 0.99`) to detect recent parental relatedness (e.g. cousin marriage, `sum ROH >= 20 cM`) vs. small long-term effective population size ($N_e$, excess `4–8 cM` ROH). Compare directly against Erfurt, Tàrrega, Norwich, and ancient Levantine baselines.
- **Uniparental lineages:** `HaploGrep3` (`phylotree-rcrs@17.3`, NUMT-gap-aware range + full consensus pairwise diff matrix) for all `27` mtDNAs; `yhaplo` + direct pileup of diagnostic ISOGG/YFull chrY SNPs (`MQ >= 30`, `BQ >= 30`) + pairwise chrY divergence across all `25` males. Compute haplogroup diversity ($h$) and test whether the `25`-male cohort reflects patrilineal clustering/bottleneck or diverse paternal origins.
- **Subgroup homogeneity (`I158xx` vs `I224xx` vs `2026 BP` `I223xx`) & internal ancestry clusters:**
  - West Eurasian PCA projection (all 1240K + TV-only, checking `.AG` vs `.AG.TW` separation).
  - Kin-pruned formal symmetry tests: $f_4(\text{I158xx\_2075BP}, \text{I224xx\_2075BP}; X, \text{Mbuti})$ across `15+` ancient/modern Eurasian and African test populations $X$ (all SNPs and TV-only, `5 cM` block jackknife), plus `qpWave` rank-1 test (`p >= 0.05` consistent with single cladal stream relative to outgroups; `|Z| >= 3` all SNPs and `|Z| >= 2` TV required to claim population differentiation).
  - Individual outlier screen: per-individual $f_4(\text{Ind}_i, \text{Cohort\_Rest}; X, \text{Mbuti})$, individual `qpWave` against cohort core, and hierarchical clustering on PCA + pairwise `ancIBD` sharing to test for distinct ancestry clusters or non-local outliers.

### Module B — Broader Ancient Levantine, Eastern Mediterranean, and Neighboring Placement

- **Reference panel (from `8baa81f0...` bundle, filtered for `QC`/`hold` and kin-pruned, stratified by capture `.AG`/`.TW` vs shotgun `.SG`):**
  - Levant transect: `Levant_N`/`PPNB`, `Levant_ChL` (`Peqi'in`), `Levant_MBA`/`LBA` (`Sidon`, `Megiddo`, `Ashkelon_LBA`, `Hazor`, `Baq'ah`, `Alalakh`), `Levant_IA`/`Phoenician` (`Akhziv`, `Ashkelon_IA1/2`, `Beirut`), `Levant_Roman_Byzantine` (`Lebanon_Roman`, `Syria_Roman`/`Tell Masaikh`, `Qornet ed-Deir`, `Chhim`, `Ej-Jaouze`, `Jordan_Roman`), `Levant_Medieval` (`Sidon_Crusader`, `Tell el-Hesi`, `Tell Qarassa`).
  - Neighboring & Mediterranean comparators: `Egypt_ThirdInt_Ptolemaic_Roman` (`Abusir el-Meleq`), `Anatolia_IA_Hellenistic_Roman_Byzantine`, `Mesopotamia_Iran_Zagros_IA_Parthian`, `Caucasus_Armenia_IA_Roman`, `Arabia_Soqotra`, `Aegean_Greece_Classical_Hellenistic_Roman`, `Italy_Imperial_Roman` (`Levant`/`Anatolia`-shifted vs core), `Italy_Republican_IronAge`, `Punic_NorthAfrica` (`Kerkouane`, `Carthage`), `NorthAfrica_Maghreb_IA_Roman`.
- **Tests:**
  - Outgroup-$f_3(\text{Mbuti}; \text{SE\_2075BP}, X)$ on capture-matched and TV-only sites.
  - Pairwise symmetry $f_4(\text{Mbuti}, \text{SE\_2075BP}; X, Y)$ and $f_4(\text{Mbuti}, X; \text{SE\_2075BP}, \text{Levant\_Control})$ (all SNPs + TV-only, capture-matched).
  - Formal `qpWave` and `qpAdm` (`ADMIXTOOLS 8.0.2`, rotating/fixed right-population sets with standard West Eurasian/African outgroups; `p >= 0.05` + feasible weights `[0, 1]` + TV replication).
  - Cross-atlas `14,478`-person kinship & uniparental scan (identifying any close/distant relatives or exact Y/mt matches in `genetic-networks`).

### Module C — Extension to Erfurt, Tàrrega, and Norwich + Competing Jewish-History Hypotheses

- **Medieval Jewish strata (kept strictly distinct, never collapsed blindly):**
  - `Erfurt_ME` (`n = 12` core, excluding `I14852` and close-kin duplicates in pruned sensitivity), `Erfurt_EU` (`n = 11`), `I14852` (separately),
  - `Tarrega_Western` (`ROQ1, ROQ4, ROQ5, ROQ7`), `Tarrega_Iberian` (`ROQ2, ROQ3, ROQ13`, kin-pruned `ROQ2`/`ROQ13`), plus supplementary Tàrrega burials where covered,
  - `Norwich_1190CE` (`SB604`, `SB605`, `SB676`, with shotgun `.SG` vs capture `.AG`/`.TW` attraction audited via TV-only and `.SG` controls!).
- **Geographically & chronologically relevant controls (mandatory for every claim of disproportionate sharing):**
  - *Alternative ancient Levantine/EM sources:* `Levant_MBA/LBA` (`Megiddo`/`Sidon`), `Levant_IA` (`Akhziv`/`Ashkelon_IA`), `Levant_Roman_Byzantine` (`Lebanon_Roman`, `Syria_TellMasaikh`, `Qornet ed-Deir`), `Egypt_Ptolemaic_Roman`, `Anatolia_Roman`, `Italy_Imperial_Roman`, `Aegean_Roman`, `Punic_Kerkouane`.
  - *Contemporary / comparative target controls:* Non-Jewish Medieval Europe (`Medieval_Germany`, `Medieval_Iberia`, `Medieval_England`, `Medieval_Italy`), `Italy_Imperial_Roman`, modern Levantine/Mediterranean `.DG` (`Palestinian`, `Druze`, `Bedouin`, `Lebanese`, `Syrian`, `Sardinian`, `Italian`, `Ashkenazi` / `Moroccan` / `Italian` / `Turkish` Jewish where available).
- **Four convergent tests:**
  1. **Allele-frequency specificity ($f_4$):**
     - Test 1 (source specificity — does a medieval Jewish stratum share more drift with `SE_2075BP` than with other ancient Levantines?): $f_4(\text{Mbuti}, \text{MJ\_stratum}; \text{SE\_2075BP}, \text{Ancient\_Levant\_Control})$.
     - Test 2 (target specificity — does `SE_2075BP` share more drift with medieval Jews than with matched Mediterranean/European comparators?): $f_4(\text{Mbuti}, \text{SE\_2075BP}; \text{MJ\_stratum}, \text{Control\_Target})$.
     - Require `|Z| >= 3` (all SNPs) AND `|Z| >= 2` (transversions only), consistent direction across `.AG`-only vs `.TW`-only subsets and kin-pruned subsets, to advance disproportionate allele sharing.
  2. **Admixture source modeling (`qpAdm`):** Model `Erfurt_ME`, `Erfurt_EU`, `Tarrega_Western`, `Tarrega_Iberian`, and `Norwich` with competing Levantine sources (`SE_2075BP` vs `Levant_BA` vs `Levant_IA` vs `Levant_Roman_Byz` vs `Egypt`) plus Southern/Central European (`Italy_Imperial`/`Italy_IA`/`Medieval_Europe`) and Maghrebi/East European components where appropriate; compare fit $p$-values, standard errors, and rotating competition (`SE_2075BP` in Left vs Right outgroups).
  3. **Diploid phased haplotype (`ancIBD v0.8`) & raw-BAM verification:**
     - Run all-vs-all `ancIBD` (`min_cm = 4.0`, summarizing `>= 4`, `>= 6`, `>= 8`, `>= 12 cM`) across `SE_2075BP` (`n = 27`), `MJ_35` (Erfurt + Tàrrega + Norwich), `s52` (`10` post-0 CE ancient Levant/Arabia/Nubia + `161` modern `.DG` genomes), `s43` (`8` Late Antique Mediterranean `.SG` genomes), and `SI-45.SG` (Sidon).
     - Explicitly control for: (a) **temporal separation** (~1,300–1,475 yr between `~125 BCE` and `1190–1349 CE`, contrasting `SE_2075BP` rate vs `~400–800 CE` Levantine and Late Antique Mediterranean controls rather than reading raw length naively), (b) **coverage/imputation quality** (`aut_GP99 >= 0.70` restricted sensitivity + regression/stratification on pair `min_GP99`), (c) **endogamy & ROH** (pruning close kin within `SE_2075BP` and within Erfurt/Tàrrega/Norwich, testing whether sharing concentrates in high-ROH individuals or a single founder locus), and (d) **background Levantine ancestry** (checking whether sharing scales with Levantine ancestry fraction across `Erfurt_ME`, `Erfurt_EU`, `Tarrega_Western`, `Tarrega_Iberian`, `Norwich`, and modern Levantines).
     - Verify every candidate `SE_2075BP × MJ` tract (`>= 6 cM` and top `4–6 cM` multi-carrier hubs) on **imputation-free raw BAMs** (raw `IBS0` and raw `2M` inside/outside mismatch ratio) and check overlap with Study 22's `8` Levantine–Medieval Jewish hubs!
  4. **Uniparental & rare-variant overlap:** Compare `SE_2075BP` Y-DNA and mtDNA clades directly against Erfurt, Tàrrega, Norwich, and the `14,475`-person `genetic-networks` lineage table, and check `< 3%` MAF transversion sharing (`AllRare` / Study 12–13 markers) for any differential enrichment.

## 4. Competing Hypotheses and Identifiability Bounds

- **H1 (Preferential ancestral continuity):** `SE_2075BP` represents a closer ancestral proxy to the Levantine component of medieval European Jews (Erfurt/Tàrrega/Norwich) than Bronze Age, Iron Age, or later Roman/Byzantine Levantine controls—evidenced by significant positive $f_4$ in both all-SNP and TV-only capture-matched tests, superior rotating `qpAdm` fit when competing against other ancient Levantines, and/or excess raw-BAM-verified `ancIBD` sharing per pair after controlling for coverage, kin pruning, ROH, and temporal depth.
- **H2 (Broad ancient Levantine continuum):** `SE_2075BP` shares ancestry with medieval Jews primarily as one member of a broad Iron Age / Hellenistic / Roman Levantine genetic continuum, indistinguishable from neighboring ancient Levantine cohorts once ancestry proportion, assay type, coverage, and endogamy are controlled.
- **H3 (Internal heterogeneity / non-uniform demography):** The `25M : 2F` sex skew and/or `I158xx` vs `I224xx` vs `2026 BP` grouping reflects structured subgroups, admixture, or specialized demographic sampling (e.g., kin-clustered males, mobile garrison/workforce, or distinct local/non-local individuals) rather than a single unstructured residential cemetery.
- **Identifiability boundaries:** Over `~45–53` generations (`~125 BCE` to `1190–1349 CE`), neutral single-path IBD tracts average `~2 cM`, so absence of `>= 8–12 cM` IBD cannot refute ancestry continuity, while `4–6 cM` tracts can reflect ancient pre-diaspora Near Eastern haplotypes shared across Levantine and Mediterranean populations (as shown in Study 22). Conversely, even strong genetic affinity to `SE_2075BP` cannot independently assign a historical ethnonym or archaeological site to embargoed burials.
