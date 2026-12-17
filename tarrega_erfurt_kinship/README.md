# Tàrrega–Erfurt Kinship and Comparative Medieval Jewish Studies

Dedicated study track investigating the biological, demographic, and historical context of **`ROQ7`** (adult male, July 1348 CE Tàrrega pogrom mass grave, Catalonia, Spain; Y-DNA `E2a`, mtDNA `R0a4`) and **`I14852`** (older female, aged `60+` years, 14th-century Erfurt Ackerhof Jewish cemetery, `Erfurt-ME` cluster, Thuringia, Germany; mtDNA `H6a1a1a`), together with broader comparative analyses across the Tàrrega, Erfurt, and 1190 CE Norwich medieval Jewish assemblages.

This track builds directly on:
- Goldman, D. S. *An Apparent Paternal-Line Second-Degree Relative Pair Linking 1348 CE Tàrrega and 14th-Century Erfurt* (2026).

## Plan and Study Roadmap

Read [`PLAN.md`](PLAN.md) for the complete pre-registered hypotheses, diagnostic prediction matrix, public input datasets, controls, statistical limits, and verification criteria.

Study modules inside this directory:
1. **[`01_within_cohort_standing/`](01_within_cohort_standing/README.md)** *(complete, verified)* — Per-individual `f4` ancestry battery, modern Behar 2013 diaspora `f4`, within-cemetery `P0` centrality, coverage-downsampled `272`-Ashkenazi IBD rates, and projected West Eurasian/Jewish PCA across all 11 Tàrrega, 33 Erfurt, and 6 Norwich burials.
2. **[`02_hap_roh_bottleneck/`](02_hap_roh_bottleneck/README.md)** *(complete, verified)* — Official `hapROH` (`4–20 cM` and `>= 20 cM`) founder-bottleneck profiles, `ROQ7`-depth coverage-downsampling validation, and `MLE_ROH_Ne` effective population size estimates across 1348 CE Tàrrega, 14th-century Erfurt, 1190 CE Norwich, and non-Jewish medieval European controls.
3. **[`03_diploid_imputation_ancibd/`](03_diploid_imputation_ancibd/README.md)** *(complete, verified)* — Official raw-BAM `READv2` / `KIN`, damage-masked `GLIMPSE2 v2.1.0` diploid imputation (`chr1–22` + `chrX`), official `ancIBD v0.8` + phasing-switch-immune GP-Cotterman HMM + raw `AADR 2M` `p_0` verification (`1,183.0 cM`, `28` tracts, `IBD2 = 0`, `chrX = 0`), sex-specific Bayesian pedigree posterior, direct `chrY`/`MT` pileups, and Mendelian-anchored parental-side deconvolution of `ROQ7` (`H1` over `H2b`).
4. **[`04_medieval_jewish_strata/`](04_medieval_jewish_strata/README.md)** *(complete, verified)* — Four-way medieval European Jewish stratification (`Tarrega_Iberian`, `Tarrega_West`, `Erfurt_ME_core`, `Erfurt_EU`, plus `Erfurt_I14852`, `Western_Bridge`, and `Norwich_1190`) using `1,460` official `ADMIXTOOLS 8.0.2` `qpWave`/`qpAdm` runs (`467` `AADR v66.p1` references, all SNPs + transversions + strict `allsnps: NO`), `5 × 5` cross-stratum diploid `ancIBD`, Hudson `F_ST`, stratified `hapROH` `MLE_ROH_Ne`, and all-11 Tàrrega burial classification.
5. **[`05_norwich_network_dates_diaspora/`](05_norwich_network_dates_diaspora/README.md)** *(complete, verified)* — Resolution of `AADR v66.p1`'s Norwich `ATLAS` `Q < 30` transition bias (`PRJEB55223`), 37-genome 3-site diploid `ancIBD`/`uHMM` network linking 1190 CE Norwich to `I14852` (`58.0 cM`) and `Tarrega_West` (`27.5 cM` vs. `Tarrega_Iberian` `5.8 cM`), bilateral `37 × 272` living Ashkenazi overlap (`ROQ7` inside vs. outside `ROQ7 × I14852` `IBD1`), `Behar 2013` global diaspora `f_3`/`f_4`, official Moorjani Lab `DATES v4010` + `ancIBD` multi-epoch chronology, 3-way `ROQ7 × I14852` haplotype triangulation, and `ROQ7` Y-DNA `E2` audit.
