# Study 1 Design — Integrated Paleogenomic Profile of Medieval *Tsarfat* Jewry

## 1. Objective

Construct and audit an integrated diploid and allele-frequency profile of medieval ***Tsarfat*** (northern-French and Anglo-Norman) Jewry by combining its three dispersed archaeological proxies—`Tarrega_West` (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`), Erfurt's western outlier (`I14852`), and 1190 CE Anglo-Norman `Norwich_1190` (`SB605/606/671`, `SB676`, `SB696`)—and compare this profile systematically against ***Ashkenaz*** (`Erfurt_ME_core`, `n = 12`), ***Knaan*** (`Erfurt_EU`, `n = 11`), and ***Sepharad*** (`Tarrega_Iberian`, `ROQ2`, `ROQ3`, `ROQ13`), as well as living Jewish diaspora populations (`Behar 2013` `khazar3` and `272` Gladstein–Hammer Ashkenazi controls).

Zero new network downloads are required: all analyses run on already-imputed `geekom` diploid BCFs (`te32.chr{1..22,X}.bcf`), public `AADR v66.p1` caches, `Behar 2013` PLINK binaries, the official `hapROH` 1000G reference panel, and verified Study 5 clean Norwich `ancIBD` / `qpWave` / `qpAdm` outputs.

---

## 2. Pre-Registered Hypotheses

### H1. Internal *Tsarfat* Cladality and Kinship-Pruned Reference Structure
- **H1a (Single *Tsarfat* ancestry clade):** All five 14th-century *Tsarfat* genomes (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`, `I14852`) plus transversion-clean 1190 CE `Norwich_1190` fit a single stream (`qpWave` rank `0`, `p >= 0.05`) on deep West Eurasian outgroups, with kinship-pruned `Tsarfat_4_ROQ` (`ROQ1, 4, 5, 7`) and `Tsarfat_4_I14852` (`ROQ1, 4, 5, I14852`) showing indistinguishable allele frequencies (`F_ST` near zero) and stable `qpAdm` proportions.
- **H1b (Internal heterogeneity):** `ROQ1` or `Norwich_1190` breaks cladality with `ROQ4, ROQ5, ROQ7, I14852` (`qpWave` `p < 0.01`), requiring subdivision of the peripheral proxy cohort.

### H2. Modern Jewish Diaspora Modeling Across the Four Medieval Spheres (`Behar 2013`)
- **H2a (Differentiated modern legacy):** Using `ADMIXTOOLS 8.0.2` `qpWave`/`qpAdm` and block-jackknife `f4` across `Behar 2013` (`khazar3`), modern **French Jews** (`FranceJewF`) and **Western Ashkenazi Jews** (`ashkenazy*w`) model with strong *Tsarfat* / *Ashkenaz* affinity and lower *Knaan* (`Erfurt_EU`) admixture than **Eastern Ashkenazi Jews** (`ashkenazy*e`), and **Turkish/Bulgarian Sephardic** and **Italian Jews** shift away from *Ashkenaz*/*Knaan* toward `Tarrega_Iberian` (*Sepharad*) and Mediterranean baselines.
- **H2b (Undifferentiated Western medieval pools):** Modern Ashkenazi, French, Italian, and Sephardic Jews show no significant `f4` separation among `Tsarfat`, `Ashkenaz` (`Erfurt_ME_core`), and `Sepharad` (`Tarrega_Iberian`), with only `Knaan` (`Erfurt_EU`) differentiating Eastern Ashkenazim.

### H3. Genome-Wide Ashkenazi Founder-Drift Enrichment & Functional Locus Audit
- **H3a (Shared pre-1190 *Tsarfat*–*Ashkenaz* founder drift with stronger local Rhineland amplification):** Across `> 1,000` LD-pruned alleles strongly shifted in living Ashkenazim (`AJ272`) relative to Mediterranean Europeans (ascertained strictly outside medieval samples), *Tsarfat* (`Norwich_1190` TV + `ROQ1, 4, 5, 7, I14852`) carries substantial Ashkenazi founder-drift enrichment far exceeding `Tarrega_Iberian`, with `Erfurt_ME_core` matching or exceeding *Tsarfat* owing to its tighter local bottleneck (`N_e = 951` vs. `~2,300`).
- **H3b (Post-split Ashkenazi-only drift):** Founder-drift alleles are restricted to `Erfurt_ME_core` and `Erfurt_EU`, leaving *Tsarfat* indistinguishable from `Tarrega_Iberian`.
- **Functional & Pathogenic Audit Gate:** Because `te32` was imputed against 1000G Phase 3 (lacking Ashkenazi WGS haplotypes), imputed screening is restricted strictly to variants with `INFO >= 0.40` (`LRRK2 G2019S`, `GBA N409S`, `MCM6/LCT rs4988235`, `HERC2 rs12913832`, `MC1R rs1805007/008/009`, `FCN2 rs17514136`, `NLRP14 rs10839708`, `ASPA rs12948217`) supplemented by direct capture/array calls (`1240k`/`2M` sites such as `F11`, `SLC24A5`, `SLC45A2`, `ERAP2`) and `I14852.AG.TW` vs. `I14852.AG` replicate concordance.

### H4. Chromosomal IBD Hotspots, `chrX`/Autosome Balance, Complete `hapROH`, and Uniparental Repertoire
- **H4a (Shared chromosomal founder landscape & divergent maternal bottleneck):** Chromosome-by-chromosome `272`-Ashkenazi IBD sharing correlates positively between *Tsarfat* and *Ashkenaz* (`Erfurt_ME_core`), `chrX`-versus-autosome (`X/A`) ancestry reflects shared Mediterranean/European formation, adding `ROQ1` keeps *Tsarfat* `hapROH` `MLE_ROH_Ne` wider than `Erfurt_ME_core`, and maternal `K1a1b1a` enrichment (`Erfurt_ME_core`) sharply separates Rhineland *Ashkenaz* from *Tsarfat* (`ROQ1, 4, 5, 7, I14852` + `Norwich_1190`).

---

## 3. Execution Plan & Validation Gates

1. **Stage 1 (`stage1_tsarfat_homogeneity_and_modern_modeling.py`, `geekom` `< 3 min`):**
   - Extract strictly public `anc_geno` from `tier1_full.npz` + `roquetes_11_called.npz`, run official `ADMIXTOOLS 8.0.2` `qpWave` & `qpAdm` on `Tsarfat_5`, `Tsarfat_4_ROQ`, `Tsarfat_4_I14852`, `ROQ1`, and transversion-clean `Norwich_1190`.
   - Overlap `Behar 2013` (`khazar3`) with both diploid `te32.chr1..22.bcf` (`GP >= 0.90`) AND raw capture `AADR`/`roquetes_11_called.npz` (cross-verifying imputed vs. raw calls!); run pairwise `f4` contrasts and `ADMIXTOOLS 8.0.2` `qpWave`/`qpAdm` modeling living `Western_Ashkenazi`, `Eastern_Ashkenazi`, `France_Jew`, `Italy_Jew`, `Turkish_Sephardic`, `Bulgarian_Sephardic`, and `Morocco_Jew` across the four medieval spheres.
   - Export kinship-pruned *Tsarfat* allele-frequency summary (`tsarfat_homogeneity_qpwave.tsv`, `tsarfat_qpadm_ancient.tsv`, `modern_jewish_4sphere_f4.tsv`, `modern_jewish_4sphere_qpadm.tsv`, `tsarfat_af_divergence_fst.tsv`).
2. **Stage 2 (`stage2_founder_drift_and_functional_audit.py`, `geekom` `< 2 min`):**
   - Ascertain Ashkenazi founder-drift alleles strictly on `tier2_matched.npz` (`272` AJ controls) vs. `1000G` `CEU/TSI` (`sim_donors_1kg.npz`) and `Behar 2013` Mediterranean/Levantine controls (`|AF_AJ272 - AF_MedEUR| >= 0.15`, all SNPs & transversions); score every medieval burial and sphere with block-jackknife SEs (`founder_drift_enrichment.tsv`, `founder_drift_per_individual.tsv`).
   - Audit all high-`INFO` (`>= 0.40`) Table 6 variants in `te32.chr*.bcf` plus directly captured `1240k`/`2M` functional/pathogenic sites and `I14852` technical-replicate concordance (`functional_and_founder_variants.tsv`).
3. **Stage 3 (`stage3_ibd_landscape_chrx_roh_uniparental.py`, `geekom` `< 3 min`):**
   - Compute chromosome-level (`chr1–22`) `272`-Ashkenazi IBD density (`cM/Morgan`) across all four spheres (`chr_ibd_landscape.tsv`).
   - Analyze non-PAR `chrX` vs. autosomal heterozygosity, `F_ST`, `Q`-ratio, and `f4` (`AncLevant` vs. `Europe`) using `te32.chrX.bcf` + `chrx_1240k_nonpar.npz` (`chrx_vs_autosome_audit.tsv`).
   - Run official `hapROH` on `ROQ1` (joining Study 2 `ROQ4, 5, 7, I14852` + `Erfurt_ME_core` + `Erfurt_EU` + `Tarrega_Iberian`) to compute complete 5-genome & kinship-pruned 4-genome *Tsarfat* `MLE_ROH_Ne` (`tsarfat_haproh_ne.tsv`).
   - Compile complete uniparental (`chrY`/`mtDNA`) inventory across all four spheres and test `K1a1b1a` enrichment (`uniparental_4sphere_repertoire.tsv`).
4. **Figures, Report, Verification, & Commit (`laptop`):**
   - Generate 3 publication-grade PDF/PNG figures (visually inspecting every PNG), write calibrated peer-level `README.md`, build standalone `verify.py`, update root `README.md`, verify `100%` pass across all suites, and commit cleanly on local `main`.
