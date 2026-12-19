# Study Design: Systematic Kinship Discovery and Pedigree Validation Across Medieval Jewish Cohorts (`medieval_jewish_kinship`)

## 1. Scientific Scope and Motivation

Prior analyses in [`../tarrega_erfurt_kinship/`](../tarrega_erfurt_kinship/README.md) focused deep raw-read, unphased-tract, and pedigree validation on the cross-site relative pair `ROQ7 × I14852` (`1,183.0 cM` autosomal `IBD1`), leaving two concrete gaps across the broader medieval Jewish ancient-DNA corpus:

1. **Screened-but-unvalidated pairs within and across Tàrrega, Erfurt, and Norwich:** The 37-genome diploid screen (`ancibd_3site_pair_summary.tsv`) surfaced multiple additional elevated pairs—including `ROQ2 × ROQ13` (`252.6 cM` `ancIBD`, `333.0 cM` `uHMM`, `20.89 cM` `chrX` across distinct Tàrrega graves `FS 166` and `FS 54`), unannotated `Erfurt-ME` pairs (`I13863 × I14851` `304.1 cM` `ancIBD` / `432.7 cM` `uHMM`; `I14741 × I14903` `244.6 cM` `ancIBD`; `I13863 × I13870` `147.2 cM`), `Erfurt-EU` `I14847 × I13866` (`102.2 cM`, max `43.2 cM`), Norwich within-site pairs (`SB696 × SB676`, `SB696 × SB605`, `SB605 × SB676`), and elevated cross-site pairs (`SB605 × I14736`, `SB676 × I14852`, `SB676 × ROQ7`, `I13870 × ROQ7`)—without uniform imputation-free raw-`p0` tract verification, `chrX` compatibility audits, or stratum-background-calibrated pedigree posteriors.
2. **Un-screened sub-imputation-floor Jewish burials and unlabeled historical `AADR v66.p1` genomes:** Fourteen sequenced burials across the three Jewish sites (`4` Tàrrega: `ROQ10`, `ROQ11`, `ROQ12`, `ROQ15`; `9` Erfurt: `I14846`, `I14848`, `I14849`, `I14854`, `I14855`, `I14898`, `I14899`, `I14900`, `I14901`; `1` Norwich: `SB604.SG`) were omitted from the 37-genome imputed matrix, and `AADR v66.p1` contains thousands of West Eurasian, Mediterranean, and Near Eastern genomes (`500 BCE–1850 CE`) under generic regional labels (as Norwich itself is labeled `England_Medieval`).

This study applies an ascertainment-invariant Stage 1–2 `R_dc` + `Z_all`/`Z_tv` + pseudo-haploid IBD1 HMM screen across all `50` published medieval Jewish burials and the full `500 BCE–1850 CE` West Eurasian/Mediterranean/Near Eastern `AADR v66.p1` corpus, followed by uniform Stage 3a raw-genotype tract verification, `chrX` audits, and empirical-background-calibrated diploid Mendelian gene-dropping pedigree modeling.

---

## 2. Public Inputs and Cohort Inclusion Rules

Strictly public datasets only (recorded with SHA-256 digests in `outputs/inputs.tsv`):

1. **Focal Medieval Jewish Cohort (`50` unique individuals + `7` paired Erfurt technical replicates for Gate 1):**
   - **1348 CE Tàrrega (`PRJEB107193`, `n = 11`):** `ROQ1`, `ROQ2`, `ROQ3`, `ROQ4`, `ROQ5`, `ROQ7`, `ROQ10`, `ROQ11`, `ROQ12`, `ROQ13`, `ROQ15` on the `1,145,078`-SNP `AADR v66.p1` `2M` autosomal grid (plus cached `GLIMPSE2 v2.1.0` `te32` diploid imputations for the `7` higher-coverage individuals).
   - **14th-century Erfurt (`PRJEB53475` / `PRJEB106907`, `n = 33` unique primaries + `7` paired `.AG` replicates):** All `33` individuals from `AADR v66.p1` (`WaldmanReichCell2022` + `AkbariReichNature2026` `.TW`/`.SG` upgrades; highest-SNP representation retained as primary and paired `.AG` library retained as Gate 1 self-control), plus cached `te32` diploid imputations for `24` individuals (`25` libraries).
   - **1190 CE Norwich (`PRJEB55223`, `n = 6`):** All `6` burials (`SB604.SG`, `SB605.SG`, `SB606.SG`, `SB671.SG`, `SB676.SG`, `SB696.SG`) in `AADR v66.p1` (with `SB605`/`SB606`/`SB671` treated as a known archive-identical triplet for Gate 1 and Norwich Stage 2 calls gated strictly on **transversions** due to `AADR`'s `ATLAS` `Q < 30` transition cap).
2. **Historical West Eurasian, North African & Near Eastern Background (`AADR v66.p1` `2M`, `500 BCE–1850 CE`):**
   - All `PASS` / `PROVISIONAL_PASS` / `MERGE_PASS` individuals in `2M.geno.zst` dated `500 BCE–1850 CE` (`100 <= Date mean BP <= 2450`), located in West Eurasia, North Africa, or the Near East (`Lon ∈ [-30, 65]`), with `>= 10,000` autosomal `1240k` SNPs, deduplicated to one highest-SNP primary per `Master ID` (`~5,900` unique individuals).

---

## 3. Pre-Registered Stages, Hypotheses, and Validation Gates

### Stage 1–2: Ascertainment-Invariant Double-Centered `R_dc` + Pseudo-Haploid IBD1 HMM Screen
- **Mask & SNP Filter:** Align on the `1,145,078` unambiguous `AADR 2M` autosomal SNPs; mask `chr6` MHC (`25–35 Mb`) and `chr8p23` (`7–13 Mb`); retain polymorphic SNPs with `n_call >= 50` and $H_s = 2 f_s (1 - f_s) \ge 0.02$ across the historical primary panel.
- **Double-Centering Against an Unbiased Multi-Region Baseline:** Compute pairwise heterozygosity-normalized mismatch $R_{ij} = \text{mis}_{ij} / \sum H_s$ on both all SNPs and transversions (`TV`). Compute each genome's baseline $b_i$ as its median $R_{i,k}$ across a geographically stratified `500`-individual non-Jewish historical West Eurasian/Mediterranean reference panel (excluding each individual's own site). Form $R_{\mathrm{dc}}(i,j) = R_{ij} / (b_i b_j / \tilde{b})$. Using a fixed external historical baseline eliminates the within-site bottleneck distortion that caused pooled `READv2` to miss `ROQ2 × ROQ13`.
- **Variance-Stabilized $Z$-Scores:** Calibrate $Z_{\mathrm{all}}$ and $Z_{\mathrm{tv}}$ standard errors against an empirical distant-pair non-Jewish baseline (`>= 1,000 km`, `ov_all >= 10,000`) to unit MAD (`SD ≈ 1.0`).
- **Pseudo-Haploid IBD1 HMM & Allele-Symmetry Audit:** Run the LD-thinned (`>= 0.035 cM`) $0.75\,e_0$ two-state pseudo-haploid IBD1 HMM (all SNPs and transversions, `<= 2.0 cM` posterior stitching) plus genome-wide and tract-level alt/ref sharing symmetry (`k1_alt`, `k1_ref`) on:
  - All `1,225` pairs within and across the `50` medieval Jewish individuals (`ov_all >= 3,000`, `ov_tv >= 600`),
  - Every `focal Jewish × historical AADR` cross-pair (`~296,000` pairs) meeting screening triggers ($Z_{\mathrm{all}} \ge 4.0$ with $Z_{\mathrm{tv}} \ge 2.0$, OR $Z_{\mathrm{tv}} \ge 4.2$ for Norwich/transition-affected libraries, OR $R_{\mathrm{dc,tv}} \le 0.90$), and
  - Positive controls (Gate 1 & Gate 2) plus `300` random non-Jewish distant negative controls (Gate 3).
- **Unannotated Historical Jewish-Profile Screen:** In parallel, score every non-Jewish historical `AADR` genome (`500 BCE–1850 CE`, `>= 50,000` SNPs) for mean double-centered transversion affinity toward the `3`-site medieval Jewish panel (`Erfurt-ME` + `Norwich` + `Tàrrega`) relative to non-Jewish medieval regional comparators, plus `f4(Yoruba, X; Medieval_West_Europe, Erfurt_ME)` on transversions, using Norwich (`England_Medieval`) as a built-in positive control to test whether any unlabeled medieval Jewish burials exist in `AADR v66.p1`.

### Stage 3a: Uniform Raw-Genotype Tract Verification, `chrX` Audit, and Stratum-Calibrated Pedigree Posteriors
- **Full `496`-Pair `te32` `uHMM` Matrix:** Run the unphased diploid GP-Cotterman Forward–Backward HMM (`1000G MED` AF, LD-thinned `>= 0.05 cM`, `rate_out = 3.0`, `eps = 0.005`, plus `cohort AF` sensitivity check) across all `496` pairs of the cached `32` Tàrrega + Erfurt imputed genomes to build exact empirical unrelated background distributions for every stratum combination (`Tarrega_Iberian`, `Tarrega_West`, `Erfurt_ME`, `Erfurt_EU`, and cross-site pairs).
- **Imputation-Free Raw `AADR 2M` `p0` Tract Partition Verification:** For every candidate pair above threshold (`ancIBD >= 80 cM`, `uHMM >= 120 cM`, or `max_tract >= 25 cM`)—explicitly including `ROQ2 × ROQ13`, `I13863 × I14851`, `I14741 × I14903`, `I13863 × I13870`, `I13865 × I13863`, `I14847 × I13866`, `I14738 × I13869`, `ROQ7 × I13870`, `ROQ7 × I14852` (benchmark), and all elevated Norwich within-site and cross-site pairs (`SB696 × SB676`, `SB696 × SB605`, `SB605 × SB676`, `SB605 × I14736`, `SB676 × I14852`, `SB676 × ROQ7`, `SB676/696 × I14853`)—partition raw un-imputed `AADR 2M` calls into:
  1. `ancIBD ∩ uHMM` (shared calls),
  2. `uHMM-only` (switch-fragmented or over-merged excess), and
  3. `Outside both` (background baseline),
  reporting raw `p0_all`, `p0_tv`, `5 Mb` block-jackknife SE, and `Z`-score for mismatch depression inside vs. outside tracts. This separates genuine `GLIMPSE2` switch-fragmented IBD1 (`p0 ≈ 0.75 × baseline`) from low-coverage or founder-endogamy `uHMM` over-merging (`p0 ≈ baseline`).
- **Direct `GP >= 0.99` `IBS0` & `chrX` Audit:** Score `GP >= 0.99` opposite-homozygote rates per called autosomal tract and across `chX.h5` (`43,058` `chrX` SNPs) for all `te32` candidate pairs, explicitly auditing `ROQ2 × ROQ13`'s `20.89 cM` `chrX` segment for haploid-male (`ROQ2`) vs. diploid-female (`ROQ13`) allele compatibility (`IBS0` inside vs. outside the tract).
- **Diploid Mendelian Gene-Dropping Pedigree Posterior (Empirical Stratum Background):** Simulate `15,000` pedigrees per degree/topology (`Degrees 2–7` Full and Half, sex-specific human recombination `2,718 cM` male / `4,364 cM` female, plus `Unrelated_Stratum_BG`) adding empirical unrelated stratum-specific `uHMM`/`ancIBD` background directly into every simulated draw, with runtime theoretical-mean assertions (`|obs - theory| / theory < 0.03`). Report `1D` (`sum >= 8 cM`) and `4D` (`sum >= 8`, `sum >= 12`, `n >= 12`, `max_cm`) posteriors, alongside explicit `chrX`, `mtDNA`, `Y-DNA`, and archaeological burial-context constraints.

---

## 4. Pre-Registered Validation Gates and Identifiability Bounds

| Gate | Benchmark | Target Criterion |
|---|---|---|
| **Gate 0** | Allele polarity & byte match (`roquetes_11_called.npz` + `2M.geno.zst` vs. `erfurt_norwich_50_aut.npz`) | `100%` exact genotype match on `I14852.AG.TW`; positive `ROQ7 × I14852` correlation (`r > 0.45`) |
| **Gate 1** | Technical duplicates (`7` Erfurt `.AG`/`.TW`/`.SG` pairs + Norwich `SB605/606/671` triplet on TV) | Median $R_{\mathrm{dc,tv}} \approx 0.500$ (`0.47–0.53`) |
| **Gate 2** | Known kin positive controls (`I14904 × I13869`, `I14850 × I14853`, `I14850/I14853 × I14898`, `I14855 × I14848/I14854`, `ROQ7 × I14852`) | All annotated `1st–3rd` degree controls recovered above Stage 2 threshold |
| **Gate 3** | `300` random non-Jewish distant negative controls (`>= 1,000 km`) | `< 1%` false positives at Stage 2 Tier-1 HMM threshold |
| **Gate 4** | Gene-dropping theoretical-mean calibration | Simulated total IBD1 means within `3%` of exact Mendelian expectations ($L \cdot 2^{-(d-1)}$) |

**Identifiability limits:**
- Inside strongly bottlenecked medieval Jewish strata (`Erfurt-ME` empirical unrelated mean `~50–70 cM` `ancIBD`; `Norwich` `~200–380 cM` across only `3` lineages), distant kinship (`>= 5th` degree) cannot be separated from cumulative community endogamy; posteriors explicitly include `Unrelated_Stratum_BG` and report overlapping degrees transparently.
- Stage 3a uses imputed BCFs/H5s and un-imputed `AADR 2M` genotypes; direct BAM read-end damage stratification, male `chrX` within-library contamination/mixture audits, and imputation of sub-floor burials (`ROQ10/11/12/15`, un-imputed Erfurt) are deferred to Stage 3b contingent on Stage 1–3a results and explicit download approval.
- Stage 2's close-kinship screen (`R_dc` + pseudo-haploid IBD1 HMM targeting `>= 80 cM`) against the `50` 12th–14th century Jewish burials cannot detect direct ancestral links from Roman or Late Antique burials (`100–500 CE`, `~35–45` generations earlier), where shared tracts decay to `~4–12 cM`, nor did Stage 2 test all-vs-all kinship *among* the Roman/Late Antique cohorts themselves. Those questions require the dedicated Stage 4 design below.

---

## 5. Planned Continuation: Stage 3b (Raw-BAM Validation) & Stage 4 (Roman / Late Antique Mediterranean & `-oLevant` Track)

Stages 1–3a (plus Figure 4 force-directed network graph) are complete and verified (`verify.py` `5/5` suites passing). Manuscript drafting is deferred until the following two planned phases are completed.

### Stage 3b: Targeted Raw-BAM Validation & `ROQ12` Diploid Imputation (Gated on Cache Check + Download Approval)
Before downloading any FASTQ/BAM, verify exact ENA file sizes and check local / `geekom` caches.

1. **Stage 3b-1 — 3-Grave Tàrrega Family Discovery & Validation (`ROQ12` + `ROQ2` + `ROQ13`, `PRJEB107193`, `~1.4 GB` FASTQs):**
   - Align and `GLIMPSE2`-impute `ROQ12` (`FS 164 UE 1213`, female, `103k` raw SNPs) on autosomes (`chr1–22`) and `chrX` alongside `ROQ2` (`FS 166`) and `ROQ13` (`FS 54`).
   - Run `ancIBD` and `uHMM` on `ROQ2 × ROQ12`, `ROQ12 × ROQ13`, and `ROQ12 × all 37 imputed Tàrrega/Erfurt/Norwich genomes` to: (a) obtain an empirical-background-calibrated degree posterior for `ROQ2 × ROQ12`, (b) test whether `ROQ12` shares `chrX` with `ROQ2` or `ROQ13` (distinguishing same-parental-side vs. opposite-parental-side 3-grave pedigree topologies), and (c) check for shorter (`8–20 cM`) cross-site IBD ties missed by pseudo-haploid screening.
   - Run direct read-level ancient-DNA damage stratification (5'/3' deaminated vs. undamaged reads), multi-read `IBS0`, and male `chrX` mixture/contamination checks across `ROQ2 × ROQ13` (`chr1–22` + `29.9 cM` `chrX`) and `ROQ2 × ROQ12`.
2. **Stage 3b-2 — Forensic Read-Level Hardening for Erfurt-ME & Cross-Site `chrX` (`I13863.AG.TW`, `I14851.AG`, `I14741.AG.TW`, `I14903.AG`, plus `I14736.AG` & `ROQ7`; `~1.1–1.4 GB` BAMs):**
   - Run direct BAM-level damage-stratified pileups and `IBS0` audits inside called autosomal tracts (`I13863 × I14851`, `I14741 × I14903`) and inside the `21.4 cM` cross-site `chrX` tract (`ROQ7 × I14736`), plus male `chrX` contamination audit on `ROQ7`.
3. **Stage 3b-3 — Optional Norwich `chrX` Check (`PRJEB55223`):**
   - First check whether Study 5 already holds cached clean-BAM alignments or `chrX` imputations for `SB605`/`SB676`/`SB696` to test Norwich ↔ Erfurt/Tàrrega `chrX` links without extra downloads. Keep `SB604.SG` (`~42 GB` BAM) deferred unless explicitly requested.

### Stage 4: Roman, Late Antique, & Early Medieval Mediterranean / `-oLevant` Kinship & Cross-Era IBD Track
1. **Stage 4a — Zero-Download All-vs-All Within-Era Kinship & Ancestry Structure (Already on Disk):**
   - Focus on the `1,983` Classical/Hellenistic/Roman/Late Antique (`500 BCE–500 CE`) genomes plus Early Medieval (`501–850 CE`) Mediterranean and `-oLevant` cohorts already extracted into `work/` and cataloged in `outputs/historical_roster.tsv`, specifically including:
     - All `27` European `-oLevant` Roman / Late Antique / Early Medieval outliers (Rome/Lazio `R42/R70/R1547/R1550`, Moselle/Sarrebourg France `R11550–R11563`, Klosterneuburg/Ovilava Austria `R10654–R10668`, Alt-Inden/Cologne `IND009` [`600 CE`], Pesaro Italy `PF28/PF32` [`600 CE`], Croatia `R3742/I26709/I26753/I33809/I33893`, Serbia `R6769`, York `3DT26`, Sardinia `I22119`, Etruscan-oLevant `R10337/R10341`),
     - `13` ~700–725 CE burials from Venosa, Basilicata (`VEN002–VEN022`),
     - Classical/Roman/Late Antique (`500 BCE–500 CE`) Italy (`237`), Spain/Portugal (`104`), Punic Tunisia (`29`, `492–274 BCE`), Lebanon (`16`), Turkey (`37`), and `501–850 CE` Mediterranean/Levantine cohorts (noting `AADR v66.p1` holds `0` passing `500 BCE–500 CE` genomes from Israel, Jordan, Syria, Cyprus, or Egypt, and `1` from Greece).
   - Run all-vs-all double-centered `R_dc` + `Z_all`/`Z_tv` + pseudo-haploid IBD1 HMM **within and across** these Roman/Late Antique/Early Medieval sites, pairing every `.SG` library with the `ATLAS` `G/C`-vs-`A/T` bias audit from Stage 2.
   - Run transversion `f4` and PCA/affinity profiling to test which Roman/Late Antique European `-oLevant` and Mediterranean burials align with the Levantine + Southern European ancestry space preceding medieval Ashkenazi and Sephardic communities (explicitly separating shared regional ancestry from founder-bottleneck drift).
2. **Stage 4b — Gated Diploid Imputation & Short-IBD (`6–12 cM`) Cross-Era Bridge Test:**
   - Contingent on Stage 4a prioritization, cache checks, and explicit download/compute approval, run `GLIMPSE2` diploid imputation + `ancIBD` (`>= 6–12 cM`) on high-coverage (`>= 500k` SNP) clean-BAM Roman/Late Antique European `-oLevant` and Mediterranean candidates to test:
     1. Within-era cross-site distant IBD (`>= 8–12 cM`) connecting Roman/Late Antique `-oLevant` and Mediterranean burials across Europe, and
     2. Cross-era short diploid IBD (`>= 6–12 cM`) between Roman/Late Antique genomes and the `37` imputed Norwich/Erfurt/Tàrrega genomes, calibrated strictly against matched non-Jewish medieval European and Roman-era null controls (same coverage/imputation pipeline, `FDR` / empirical background check).
3. **Stage 4c — Non-`AADR` Public Dataset Check:**
   - Survey public ENA/literature deposits for any newly released ancient/historical Jewish or Mediterranean diaspora burial cohorts outside `AADR v66.p1` (beyond Tàrrega `PRJEB107193`) before scoping the final manuscript.

### Stage 5: Manuscript Drafting Gate (Deferred)
- Do not draft a full paper until Stage 3b (`ROQ12` 3-grave pedigree + read-level validation) and Stage 4 (Roman/Late Antique Mediterranean & `-oLevant` screen and any approved cross-era diploid IBD follow-up) are complete, verified via `verify.py`, and scoped with respect to sister tracks (`tarrega_erfurt_kinship`, `medieval_tsarfat`, `medieval_jewish_diaspora`, `jewish_founder_populations`).
