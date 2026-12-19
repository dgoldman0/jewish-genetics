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
