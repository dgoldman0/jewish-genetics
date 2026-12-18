# Study 3: Diploid Imputation, Full-Genome IBD Architecture, Raw-BAM Kinship, and Parental-Side Deconvolution (`03_diploid_imputation_ancibd`)

## Summary

This study addresses two core questions linking **`ROQ7`** (adult male, July 1348 CE Tàrrega pogrom mass grave, Catalonia; Y-DNA `E2`, mtDNA `R0a4`) and **`I14852`** (older female, aged `60+` years, 14th-century Erfurt Ackerhof Jewish cemetery, `Erfurt-ME` cluster, Thuringia; mtDNA `H6a1a1a`) using full diploid `GLIMPSE2 v2.1.0` imputation across all `32` public Tàrrega (`7`) and Erfurt (`25`, including the standalone `I14852.AG` replicate) BAMs (`496` pairs), official raw-BAM `READv2` and `KIN`, official `ancIBD v0.8`, a phasing-switch-immune diploid GP-Cotterman HMM, imputation-free raw `AADR 2M` `p_0` partitioning, and Mendelian-anchored parental-side haplotype deconvolution:

1. **Parental-side deconvolution favors `H1` over `H2b` (both of `ROQ7`'s parents align with the Franco-Mediterranean Ashkenazi-linked pool):** Inside the `24` verified `IBD1 >= 12 cM` tracts shared between `ROQ7` and `I14852.AG.TW` (`1,145.3 cM`, `99.944%` Mendelian consistency at `GP >= 0.99`), Mendelian-anchored phase un-switching separates `ROQ7`'s paternal (`I14852`-shared) chromosome from his maternal chromosome across `147,690` SNPs (`18,884` LD SNPs) without homozygosity-ascertainment bias, validated on the symmetric `Erfurt-EU` parent–offspring control `I13869 × I14904`. Both parental haplotypes of `ROQ7` exhibit comparable Ashkenazi-linked, `Erfurt-ME`-like ancestry on modern Behar et al. (2013) `f4` (`MaghrebiJew_over_AshkE`: `H_pat Z = -3.35`, `H_mat Z = -3.14`; direct `H_pat` vs. `H_mat` contrast `Z = -0.13` on Ashkenazi vs. Maghrebi and `Z = +0.12` on Ashkenazi vs. Sephardic) and on strict leave-one-out ancient `f4` (`Erfurt-ME` pull contrast `Z = +0.61`, TV `Z = -0.50`). On modern `272`-Ashkenazi IBD sharing, `ROQ7`'s maternal haplotype (`17` primary / `43` total segments across `8` autosomes; `1.477 cM/AJ`) carries at least as much Ashkenazi founder-pool IBD as his paternal `I14852`-shared haplotype (`11` primary / `23` total across `7` autosomes; `1.019 cM/AJ`), matching the symmetric `I13869` control (`1.434` vs. `1.298 cM/AJ`). Outside every `I14852`-shared tract, `ROQ7` retains pulls toward `Erfurt-ME` over Tàrrega (`Z = -2.78`, TV `Z = -2.29`), toward `1190 CE Norwich` over Tàrrega (`Z = +3.41`), and toward Ashkenazi over Maghrebi (`Z = -5.12`) and Sephardic (`Z = -2.22`) Jews. These results weigh against `H2b` (a lone paternal migrant marrying into an unrelated Catalan/Sephardic lineage) and support `H1` (endogamous parents drawn from the same Franco-Mediterranean Jewish community), within the resolution of the imputed `1,145 cM` Mendelian-anchored windows.
2. **Diploid IBD1 architecture and refined pedigree posterior (`1,183.0 cM`, `k1 ≈ 0.34–0.38`):** Five independent estimators converge on `k1 ≈ 0.34–0.38` (`~1,180–1,250 cM` autosomal `IBD1`, `0 cM` `IBD2`, `0 cM` `chrX`): the unphased diploid GP-Cotterman HMM (`1,183.0 cM` across `28` tracts `>= 8 cM`, `4` tracts `> 100 cM` [`125.7, 113.2, 109.7, 101.2 cM`], whole `chr21` [`63.6 cM`] shared; standalone `I14852.AG` replicate `1,232.1 cM` across `30` tracts), matched-coverage `mean_IBS0` interpolation (`k1 = 0.352`, `1,248 cM`), imputation-free raw `AADR 2M` `p_0` (`k1 = 0.339–0.341`, `1,202–1,210 cM` all SNPs; `1,173–1,197 cM` TV), raw-BAM `KIN` under cross-site `p_0` (`k1 = 0.373` all / `0.417` TV, `Second Degree` with `LLR = 0.325 / 0.052` over `Third Degree`), and raw-BAM `READv2` under cross-site `p_0` (`k1 = 0.361`, `P0_mean = 0.910` on `TW`; `k1 = 0.394`, `P0_mean = 0.902` on `AG`). Official phased `ancIBD v0.8` recovered only `784.6 cM` across `40` fragmented segments (max `47.3 cM`) because `598` `GLIMPSE2` phasing switch errors across `ROQ7`'s `0.037×` non-UDG Mediterranean genome fragmented four `100+ cM` tracts and missed `~400 cM` (`29,211` raw SNPs) verified at full `IBD1` mismatch rates in raw un-imputed DNA (`raw p_0 = 0.1267` all / `0.1211` TV). Under sex-specific human recombination rates (`2,718 cM` male vs. `4,364 cM` female; `30,000` simulations/class plus empirical unrelated cross-site background), `1,183.0 cM` (`28` tracts, `9 >= 50 cM`, `4 >= 100 cM`, `chrX = 0`) falls well outside the simulated 4th-degree distribution (`P < 10^-4`, `> 5 SD`), places most posterior weight on a **paternal-line 3rd-degree relative** (`P = 89.6%` [1D sum] to `96.2%` [4D full geometry], peaking on paternal half-aunt/half-nephew, paternal great-grandmother, and paternal great-aunt/great-nephew—sitting in the upper `5–10%` single-path tail or near the center under minor community endogamy), and leaves **lower-tail paternal-line 2nd-degree** (`P = 3.8–10.5%`, specifically paternal grandmother–grandson [`p_tail = 1.2%`] or paternal half-siblings [`p_tail = 0.4%`]) plausible.

---

## 1. Public Data Provenance, BAM QC, and Empirical Damage Profiles

All `63` raw public sequencing and reference files are recorded with exact byte sizes and SHA-256 checksums in [`outputs/inputs.tsv`](outputs/inputs.tsv). Alignments and empirical read-end damage curves across all `32` BAMs (`7` Tàrrega `PRJEB107193` aligned to `hs37d5` via `bwa mem -F 2308 -q 30` with WGS + capture merged and deduplicated; `25` Erfurt `PRJEB53475` / `PRJEB106907` BAMs) are tabulated in [`outputs/bam_qc_damage.tsv`](outputs/bam_qc_damage.tsv).

- **Damage chemistry separation:** Every Erfurt BAM displays `UDG-half` damage (`5′ C→T` pos1 `2.20–11.58%`, pos2 `<= 1.10%` → exact `2 bp` terminal base-quality masking `BQ = 2`). Every Tàrrega BAM displays single-stranded non-UDG damage (`5′ C→T` pos1 `7.07–14.01%`, pos2 `3.62–8.57%`, pos3 `1.83–6.65%` → exact `5 bp` terminal masking).
- **Genetic sex calls and coverage:** All `32` sex calls match published metadata (`X/Aut` and `Y/Aut` ratios cleanly separated): Tàrrega males `ROQ4`, `ROQ2`, `ROQ1`, `ROQ7` (`1,295,210` primary unique `MQ >= 30` autosomal reads, mean length `81.4 bp`, `0.0366×` autosomal, `6.5×` `MT`); Tàrrega females `ROQ3`, `ROQ13`, `ROQ5`; `I14852.AG.TW` (`11,861,111` autosomal reads, `0.2347×`, `108.9×` `MT`) and standalone replicate `I14852.AG` (`2,294,159` reads, `0.0416×`, `37.4×` `MT`).
- **Direct BAM-level uniparental verification ([`outputs/uniparental_pileup.tsv`](outputs/uniparental_pileup.tsv), [`outputs/chry_derived_snps.tsv`](outputs/chry_derived_snps.tsv)):**
  - **Y-DNA:** Across `20,533` ISOGG SNPs (`MQ >= 30`, `BQ >= 30`, terminal masked), `ROQ7` carries `70` derived `E` and `34` derived `E2` markers (including `CTS1173` `3/3`, `CTS5436` `3/3`, `Z1015` `3/3`, `CTS309` `2/2`, `Z15723` `2/2`, `Z15740` `2/2`, and transversions `CTS4847`, `CTS6971`), distinct from `ROQ4` (`G`), `ROQ2` (`E1b1b1`), and `ROQ1` (`J`).
  - **mtDNA (`rCRS`):** Direct consensus pileups show **`14` fixed differences** between `ROQ7` (`R0a4`, `6.19×`, `10,422` sites `>= 3×`) and `I14852.AG.TW` (`H6a1a1a`, `49.99×`, `13,313` sites `>= 3×`) across `10,392` overlapping `>= 3×` bases (`12` fixed differences against standalone `I14852.AG` across `9,778` bases), inconsistent with strictly matrilineal kinship.

---

## 2. Independent Raw-BAM Kinship (`READv2` and `KIN`)

Official `READv2` ([`outputs/readv2_results.tsv`](outputs/readv2_results.tsv)) and official Popli `KIN` (`KINgaroo -r 1` + `KIN`; [`outputs/kin_official_results.tsv`](outputs/kin_official_results.tsv)) were executed across all `496` pairs of the `32` raw BAMs under four regimes: pooled `p_0` (all SNPs, transversions only) and empirical cross-site `Tàrrega × Erfurt` `p_0` (all SNPs, transversions only).

| Pair | Role | `KIN` Pooled (All / TV) | `KIN` Cross-Site (All / TV) | `READv2` Pooled (All / TV) | `READv2` Cross-Site (All / TV) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `I14852.AG.TW × I14852.AG` | Identical replicate | `Identical` (`k2=1.0`, LLR `121.7 / 114.3`) | `Identical` (`k2=1.0`, LLR `121.8 / 114.5`) | `Identical` (`P0=0.196 / 0.189`) | `Identical` (`P0=0.193 / 0.187`) |
| `I14904.AG × I13869.AG` | 1st-deg father–daughter | `Parent-Child` (`k1=1.0`, LLR `32.6 / 31.4`) | `Parent-Child` (`k1=1.0`, LLR `33.6 / 32.2`) | `First Degree` (`P0=0.732 / 0.736`) | `First Degree` (`P0=0.722 / 0.729`) |
| `I14850.AG × I14853.AG` | 1st-deg mother–son (low cov) | `Parent-Child` (`k1=1.0`, LLR `26.9 / 17.2`) | `Parent-Child` (`k1=1.0`, LLR `29.4 / 19.8`) | `First Degree` (`P0=0.748 / 0.739`) | `First Degree` (`P0=0.738 / 0.731`) |
| **`I14852.AG.TW × ROQ7`** | **Focus pair (primary)** | **`Third Degree`** (`k1=0.299 / 0.292`, LLR `2.58 / 1.78` over 2nd) | **`Second Degree`** (`k1=0.373 / 0.417`, LLR `0.33 / 0.05` over 3rd) | **`Third Degree`** (`P0=0.922 / 0.926`, `k1=0.311 / 0.296`) | **`Third Degree`** (`P0=0.910 / 0.917`, `k1=0.361 / 0.334`, `Zdown=0.40`) |
| **`I14852.AG × ROQ7`** | **Focus pair (replicate)** | `Third Degree` (`k1=0.267 / 0.276`) | `Third Degree` (`k1=0.292 / 0.290`, 2nd guess `Second`) | `Third Degree` (`P0=0.914 / 0.915`) | **`Second Degree`** (`P0=0.902 / 0.905`, `k1=0.394 / 0.379`) |

Across all `496` pairs, `ROQ7 × I14852` stands as the sole close cross-site relative pair (zero `k2` in every `KIN` regime), sitting precisely on the boundary between 2nd- and 3rd-degree relatedness (`k1 ≈ 0.30–0.42`, `KIN` cross-site `LLR = 0.05–0.33`, `READv2` cross-site `Zdown = 0.40`).

---

## 3. Diploid Imputation, `ancIBD` Phasing-Switch Audit, and Verified `1,183.0 cM` Architecture

### Imputation QC and `ancIBD v0.8` Benchmarks

Official `GLIMPSE2 v2.1.0` diploid imputation against `1000 Genomes Phase 3 GRCh37` (`2,504` individuals, `1,073` binary chunks across `chr1–22` + sex-ploidy `chrX`) achieved `mean INFO = 0.7639` across `1,101,011` `1240k` autosomal SNPs ([`outputs/imputation_qc.tsv`](outputs/imputation_qc.tsv)):
- `I14852.AG.TW`: `84.05%` sites at `GP >= 0.99` (`925,385` SNPs; `90.72%` at `GP >= 0.95`).
- `ROQ7`: `66.36%` sites at `GP >= 0.99` (`730,596` SNPs; `78.35%` at `GP >= 0.95`).
- **Validation Gate 1 (technical replicate concordance):** `I14852.AG` (`44.25%` `GP >= 0.99`) vs. `I14852.AG.TW` achieved **`99.701%` diploid genotype concordance** (`472,822 / 474,240` sites at `GP >= 0.99`).
- **Official `ancIBD v0.8` positive controls ([`outputs/ancibd_pair_summary.tsv`](outputs/ancibd_pair_summary.tsv), [`outputs/ancibd_segments.tsv`](outputs/ancibd_segments.tsv)):** `I14852.AG.TW × I14852.AG` (`3,512.86 cM`, `22` segs, `chrX = 179.67 cM`), `I14904 × I13869` (`3,210.35 cM`, `57` segs, `IBD2 = 0`, `chrX = 164.23 cM`), `I14850 × I14853` (`3,181.45 cM`, `76` segs, `IBD2 = 0`, `chrX = 131.26 cM`), `I13863 × I14851` (`304.14 cM`), `ROQ2 × ROQ13` (`252.63 cM`, `chrX = 20.89 cM`), and `I14741 × I14903` (`244.55 cM`). On `ROQ7 × I14852.AG.TW`, `chrX` IBD is **`0.00 cM`** (`0.00 cM` on `I14852.AG`), consistent with paternal-line transmission (`ROQ7` is male `XY`; absence of `chrX` IBD also occurs by chance in a fraction of maternal-side 3rd-degree paths, so `chrX = 0` favors paternal-line linkage without strictly excluding maternal 3rd-degree transmission).

### Phasing-Switch Truncation Audit and Phasing-Immune Diploid Cotterman HMM

Official phased `ancIBD v0.8` returned only `784.61 cM` across `40` fragmented pieces (max `47.31 cM`) on `ROQ7 × I14852.AG.TW` (`595.06 cM` across `41` pieces on `I14852.AG`). Direct `5-cM` opposite-homozygote (`IBS0` at `GP >= 0.99`) auditing ([`outputs/roq7_i14852_chr_ibs0_audit.tsv`](outputs/roq7_i14852_chr_ibs0_audit.tsv), [`outputs/roq7_i14852_gap_audit.tsv`](outputs/roq7_i14852_gap_audit.tsv)) exposed extensive `ancIBD` fragmentation (`18` of `23` inter-tract gaps carried `0.00–0.40%` `IBS0`) plus complete multi-tens-of-cM tracts missed entirely by `ancIBD` (such as `chr22: 44.97–74.04 cM` with `0 / 3,008` opposite homozygotes and `chr12: 128.67–157.99 cM`). Anchor tracing revealed **`598` `GLIMPSE2` phasing switch errors** across `ROQ7`'s `1,145 cM` IBD1 regions, explaining why phased `ancIBD` broke four `100+ cM` tracts into `4–5` fragments each and dropped `~400 cM`.

To avoid phasing switch-error bias, we ran an **unphased diploid GP-integrated Cotterman (`IBD0/IBD1/IBD2`) Forward–Backward HMM** on LD-thinned (`>= 0.05 cM`) `1240k` SNPs ([`outputs/uhmm_pair_summary.tsv`](outputs/uhmm_pair_summary.tsv), [`outputs/roq7_i14852_uhmm_sensitivity.tsv`](outputs/roq7_i14852_uhmm_sensitivity.tsv), [`outputs/roq7_i14852_verified_tracts.tsv`](outputs/roq7_i14852_verified_tracts.tsv)):
- **Control calibration:** `I14852.AG.TW × I14852.AG` recovers `3,538.2 cM` `IBD2` (`22` chromosomes); `I14850 × I14853` and `I14904 × I13869` recover `3,538.2 cM` (`22` chromosomes) and `3,535.3 cM` (`23` tracts) of `IBD1` with near-zero `IBD2`; empirical unrelated `Tàrrega × Erfurt-ME` pairs (`n = 90`, [`outputs/uhmm_cross_site_bg.tsv`](outputs/uhmm_cross_site_bg.tsv)) average `17.76 cM` (`median = 12.83 cM`, `1.52` tracts `>= 8 cM`).
- **Focus pair convergence:** `ROQ7 × I14852.AG.TW` recovers **`1,183.0 cM` across `28` tracts `>= 8 cM`** (`24` tracts `>= 12 cM` = `1,145.4 cM`, posterior-integrated `1,235.6 cM`, `IBD2 = 6.2 cM`, max tract `125.7 cM` on `chr10`, `4` tracts `> 100 cM`, `9` tracts `>= 50 cM`, whole `chr21` `63.6 cM`). Standalone `ROQ7 × I14852.AG` replicates at **`1,232.1 cM` (`30` tracts `>= 8 cM`, max `125.7 cM`)**. Across a `3.3×` transition-rate sweep, `5×` error-rate sweep, and `1000G MED` vs. cohort allele-frequency switch, total `IBD1 >= 8 cM` stays within **`1,147.1–1,183.9 cM`** (`27–28` tracts).
- **Imputation-free raw `AADR 2M` `p_0` check ([`outputs/roq7_i14852_uhmm_raw_p0_verify.tsv`](outputs/roq7_i14852_uhmm_raw_p0_verify.tsv)):** Partitioning un-imputed `AADR 2M` pseudohaploid calls shows that the `~400 cM` (`29,211` raw SNPs) called by the unphased HMM and missed by `ancIBD` carries **`p0_all = 0.12670` (`p0_tv = 0.12107`)**, matching the `IBD1` rate inside `ancIBD ∩ uHMM` (`p0_all = 0.12772`, `p0_tv = 0.12650`; standalone `I14852.AG` `p0_all = 0.12162`, `p0_tv = 0.11430`). Outside both (`163,915` raw SNPs, `66.1%` of SNPs), `ROQ7 × I14852.AG.TW` returns to the unrelated cross-site baseline (**`p0_all = 0.16897`**, **`p0_tv = 0.16262`**), showing no detectable excess `IBD1` in the remaining autosomal windows and yielding an imputation-free genome-wide estimate of **`k1 = 0.339–0.341` (`1,202–1,210 cM` all SNPs; `1,173–1,197 cM` TV)**, matching `mean_IBS0` interpolation (`k1 = 0.352`, `1,248 cM`).

![Diploid IBD Karyogram and Raw DNA Partition Verification](figures/fig1_diploid_ibd_karyogram_and_audit.png)

### Sex-Specific Recombination Bayesian Pedigree Posterior

Simulating `30,000` exact Mendelian pedigrees per paternal-line class under sex-specific human recombination maps (`2,718 cM` male = `0.767×` avg; `4,364 cM` female = `1.233×` avg; Bherer et al. 2017) with empirical unrelated `Tàrrega × Erfurt-ME` `uHMM` background added to every draw ([`outputs/roq7_i14852_pedigree_posterior.tsv`](outputs/roq7_i14852_pedigree_posterior.tsv)):

| Paternal-Line Pedigree Class | Sim `sum >= 8` (cM) | Sim `n >= 8` | `P(sum tail)` | `P(>=4 × 100cM)` | `Post (1D sum)` | `Post (2D sum,n)` | `Post (4D full)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2nd: Paternal Grandmother–Grandson (1M)` | `1,784.3 ± 270.8` | `24.1 ± 3.3` | `0.0122` | `0.9648` | `4.1%` | `0.7%` | `0.2%` |
| `2nd: Paternal Half-Siblings (2M)` | `1,766.5 ± 218.2` | `34.1 ± 4.0` | `0.0037` | `0.6878` | `1.7%` | `3.3%` | `2.0%` |
| `2nd: Paternal Full-Aunt–Nephew` | `1,746.8 ± 189.4` | `43.4 ± 4.5` | `0.0012` | `0.2583` | `0.8%` | `0.1%` | `0.1%` |
| `3rd: Pat. Great-Grandmother (M+M)` | `893.4 ± 223.4` | `17.8 ± 3.7` | `0.1030` | `0.1793` | `25.0%` | `3.5%` | `3.2%` |
| `3rd: Pat. Great-Grandmother (F+M)` | `886.6 ± 205.7` | `20.5 ± 4.0` | `0.0799` | `0.0760` | `22.3%` | `31.1%` | `30.5%` |
| `3rd: Paternal Great-Aunt–Great-Nephew` | `870.9 ± 183.5` | `26.3 ± 4.8` | `0.0488` | `0.0052` | `16.6%` | `20.1%` | `21.3%` |
| `3rd: Paternal Half-Aunt–Half-Nephew` | `877.8 ± 190.9` | `24.5 ± 5.2` | `0.0613` | `0.0207` | `18.9%` | `38.1%` | `39.1%` |
| `3rd: Paternal First Cousins` | `861.2 ± 159.7` | `28.9 ± 4.7` | `0.0260` | `0.0012` | `10.6%` | `3.1%` | `3.5%` |
| `4th: Paternal 4th-Degree Relative` | `439.2 ± 137.1` | `15.5 ± 4.2` | `0.0000` | `0.0000` | `0.0%` | `0.0%` | `0.0%` |

The table assigns equal prior weight to each of the nine paternal pedigrees. To give each degree equal prior weight, we average the likelihoods within each degree and normalize across degrees. The four measures are total length, the number of segments at least 8 cM long, the number at least 50 cM long and the longest segment. These simulations compare degrees conditional on paternal transmission.

Under an equal prior per kinship degree, **3rd-degree paternal-line relatedness receives `89.6%` (1D sum) to `96.2%` (4D full geometry) posterior weight**, and **lower-tail 2nd-degree paternal-line relatedness receives `3.8–10.5%`** (with `4th-degree = 0.0%`). Notably, the four `> 100 cM` tracts (`125.7, 113.2, 109.7, 101.2 cM`) are substantially more typical of low-crossover male-meiosis lineages (paternal great-grandmother, half-aunt/half-nephew, or lower-tail paternal grandmother–grandson) than of paternal first cousins (`P(>= 4 × 100 cM) = 0.0012`), and a single-path 3rd-degree link combined with a minor distant endogamous pedigree loop (`~150–250 cM`) lands squarely on `1,183 cM`. Chronologically, a 3rd-degree collateral or generational link (or lower-tail paternal grandmother–grandson) aligns cleanly with the `42`-year interval between the `1306 CE` French Jewish expulsion and the `1348 CE` Tàrrega pogrom (`I14852` aged `60+` years in 14th-century Erfurt).

![Multi-Method Convergence and Sex-Specific Bayesian Pedigree Posterior](figures/fig2_pedigree_posterior_and_cross_method.png)

---

## 4. Parental-Side Haplotype Deconvolution of `ROQ7` (`H1` vs. `H2b`)

### Removing Homozygosity-Ascertainment Bias via Mendelian-Anchored Un-Switching

Positive parent–offspring controls showed `99.992%` (`I13869 × I14904`, `545,777` SNPs) and `99.991%` (`I14853 × I14850`, `470,159` SNPs) Mendelian consistency at `GP >= 0.99`, and `ROQ7 × I14852.AG.TW` achieved `99.944%` consistency (`78` opposite homozygotes across `138,766` SNPs) inside its `24` verified `IBD1 >= 12 cM` tracts (`1,145.3 cM`). Pure Mendelian subtraction (retaining solely `ROQ7`-het / `I14852`-hom sites) introduces a subtle ascertainment bias because requiring `I14852` to be homozygous enriches `H_pat` for higher-frequency West Eurasian alleles (manifesting as a uniform `+0.005` `Yoruba`-outgroup drift shift across all West Eurasians and depressing rare-allele IBD LLR on `H_pat`). Using all `10,695` Mendelian anchors to locally orient and un-switch `GLIMPSE2`'s phased haplotypes (`598` switches removed) corrects this bias, retaining **`11,137` additional double-heterozygote sites (`147,690` total SNPs, `18,884` Tier-2 LD SNPs)** and validating `H_pat`/`H_mat` symmetry on `I13869 × I14904` (`177,225` SNPs across the identical `1,145 cM` genomic mask).

### Convergent Evidence Across Ancient LOO `f4`, Behar 2013 Diaspora `f4`, and `272`-Ashkenazi IBD

All results are tabulated in [`outputs/roq7_parental_f4.tsv`](outputs/roq7_parental_f4.tsv), [`outputs/roq7_parental_behar_f4.tsv`](outputs/roq7_parental_behar_f4.tsv), [`outputs/roq7_parental_aj272_ibd.tsv`](outputs/roq7_parental_aj272_ibd.tsv), and [`outputs/roq7_pat_mat_aj272_segments.tsv`](outputs/roq7_pat_mat_aj272_segments.tsv):

| Test / Axis | `ROQ7_H_pat` (I14852-shared) | `ROQ7_H_mat` (unshared) | `ROQ7_outIBD1` (clean) | `I14852_outIBD1` (clean) | Direct `H_pat` vs `H_mat` Contrast |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Behar 2013: `MaghrebiJew` vs `AshkE`** *(neg = AJ)* | `-0.00147` (`Z=-3.35`; TV `-2.28`) | **`-0.00153` (`Z=-3.14`; TV `-2.60`)** | **`-0.00137` (`Z=-5.12`; TV `-2.39`)** | `-0.00147` (`Z=-6.15`; TV `-3.18`) | `Z = -0.13` (TV `-0.29`) |
| **Behar 2013: `MoroccoJew` vs `AshkE`** *(neg = AJ)* | `-0.00109` (`Z=-2.14`; TV `-1.50`) | **`-0.00162` (`Z=-2.84`; TV `-2.23`)** | **`-0.00108` (`Z=-3.67`; TV `-1.52`)** | `-0.00116` (`Z=-4.36`; TV `-2.23`) | — |
| **Behar 2013: `Sephardic` vs `AshkE`** *(neg = AJ)* | `-0.00046` (`Z=-0.95`; TV `-1.03`) | `-0.00038` (`Z=-0.74`; TV `-0.76`) | **`-0.00058` (`Z=-2.22`; TV `-1.91`)** | `-0.00026` (`Z=-1.10`; TV `-1.20`) | `Z = +0.12` (TV `+0.22`) |
| **Ancient LOO: `Erfurt-ME` vs `Erfurt-EU`** *(pos = ME)* | `+0.00057` (`Z=+1.74`; TV `+0.52`) | **`+0.00089` (`Z=+2.54`; TV `+0.99`)** | **`+0.00060` (`Z=+3.27`; TV `+2.15`)** | `+0.00048` (`Z=+2.63`; TV `+2.02`) | `Z = +0.61` (TV `-0.50`) |
| **Ancient LOO: `Tàrrega` vs `Erfurt-ME`** *(neg = ME)* | `+0.00038` (`Z=+0.98`; TV `+1.78`) | `+0.00029` (`Z=+0.74`; TV `+0.61`) | **`-0.00053` (`Z=-2.78`; TV `-2.29`)** | `+0.00037` (`Z=+1.75`; TV `+2.27`) | `Z = +0.76` (TV `+0.74`) |
| **Ancient LOO: `Norwich` vs `Tàrrega`** *(pos = Nor)* | `-0.00004` (`Z=-0.08`; TV `-0.52`) | `+0.00071` (`Z=+1.42`; TV `+0.69`) | **`+0.00091` (`Z=+3.41`; TV `+1.84`)** | `+0.00032` (`Z=+1.06`; TV `-0.40`) | `Z = -0.55` (TV `-0.55`) |
| **`272`-Ashkenazi IBD (exact mask)** | `11` prim / `23` all (`1.019 cM/AJ`; `7` chrs) | **`17` prim / `43` all (`1.477 cM/AJ`; `8` chrs)** | `1.4` prim / `7.0` all (`0.293 cM/AJ`) | `13.0` prim / `26.6` all (`1.272 cM/AJ`) | Control `I13869`: `1.434` (`H_pat`) vs `1.298` (`H_mat`) |

Across both modern diaspora and ancient leave-one-out axes, the deconvolved haplotypes align with **`H1`** and weigh against **`H2b`**: `ROQ7`'s maternal haplotype is statistically indistinguishable from his paternal (`I14852`-shared) haplotype on Mediterranean/Ashkenazi ancestry (`|Z| <= 0.76` on all direct `H_pat` vs. `H_mat` contrasts) and carries multi-chromosome modern Ashkenazi founder-pool IBD (`17` primary / `43` total segments across `chr2, 3, 4, 6, 10, 12, 14, 16`) at a rate comparable to Erfurt `I13869` (`1.30–1.43 cM/AJ`). Together with the outside-`IBD1` pulls, these patterns support both parents of `ROQ7` deriving from the same Franco-Mediterranean / Ashkenazi-linked Jewish stratum—consistent with intact endogamous French-expulsion families resettling inside 14th-century Tàrrega alongside an older Iberian/Maghrebi-shifted Catalan Jewish stratum. The imputed deconvolution covers the `1,145 cM` `IBD1` mask (~32% of the autosome), with the remaining `68%` evaluated through unphased outside-`IBD1` `f4` contrasts.

![Parental-Side Haplotype Deconvolution of ROQ7 (H1 vs H2b)](figures/fig3_parental_deconvolution_h1_vs_h2b.png)

---

## 5. Reproducibility and Verification

Run the standalone verification suite locally:

```bash
python3 tarrega_erfurt_kinship/03_diploid_imputation_ancibd/verify.py
```

All `7` verification suites verify public-data boundaries, SHA-256 provenance manifests, BAM damage and uniparental calls, raw-BAM `READv2`/`KIN` benchmarks, `GLIMPSE2`/`ancIBD` imputation and kinship gates, unphased GP-Cotterman HMM + raw `AADR 2M` `p_0` partitioning + sex-specific pedigree posterior, Mendelian-anchored parental deconvolution (`H1` over `H2b`), and all PDF/PNG figures.
