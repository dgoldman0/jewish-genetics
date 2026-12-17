# Study 5 Pre-Registered Design: 1190 CE Norwich Diploid Network, Modern Diaspora Descent, Admixture Dating (`DATES`), and Triangulated Pedigree Endogamy (`05_norwich_network_dates_diaspora`)

## 1. Research Questions

Building on the four-stratum medieval Jewish framework established in Studies 1–4 (`Tarrega_Iberian`, `Tarrega_West`, `Erfurt_ME_core`, `Erfurt_EU`, plus `Erfurt_I14852` and nested `Western_Bridge`), this study investigates four remaining tractable questions using strictly public datasets:

1. **1190 CE Norwich (`PRJEB55223`) inside the 3-site diploid haplotype network:** Where do damage-masked, `GLIMPSE2`-imputed 1190 CE Anglo-Norman/French-origin Norwich Jews (`SB604`, `SB605`, `SB676`, `SB696`, `SB671`, `SB606`) sit inside the `ancIBD v0.8` and unphased Cotterman `uHMM` network relative to `Tarrega_West`, `Erfurt_I14852`, `Erfurt_ME_core`, `Tarrega_Iberian`, and `Erfurt_EU`? Does terminal damage masking remove the `-4.4%` AADR transition bias identified in Study 4 and restore clean `qpWave`/`qpAdm` modeling for Norwich?
2. **Modern Jewish diaspora descent and lineage fate of `ROQ7` and `I14852`:** Using imputed diploid calls across all `38` medieval Jewish genomes against `272` public living Ashkenazi controls (Gladstein–Hammer) and the Behar et al. (2013) global Jewish diaspora panel (`Ashkenazy_Jews`, `FranceJewF`, `ItalyJew`, `Sephardic_Jews`, `Morocco_Jews`, `AlgeriaJew`, `TunisiaJew`, `LibyaJew`, `SyriaJew`, `Iraq_Jews`, `Yemen_Jews`), how does each medieval stratum map onto living Jewish populations? Do `ROQ7` and `I14852` hit the same living Ashkenazi individuals, and do `ROQ7`'s non-`I14852` haplotypes carry independent long (`>= 12 cM`) modern Ashkenazi matches?
3. **Admixture timing (`DATES v4010`) and IBD divergence demography:** When did `Erfurt_EU` acquire its Slavic/Northern European (and East Asian) ancestry, when did `Tarrega_Iberian` acquire its Iberian and North African components relative to `Tarrega_West` and `Erfurt_ME_core`, and what coalescence timescale separates `Western_Bridge`, `Erfurt_ME_core`, `Norwich_1190`, and `Erfurt_EU` in diploid `ancIBD` tract-length distributions?
4. **3-way haplotype triangulation on `ROQ7 × I14852` and `ROQ7` Y-DNA `E2` placement:** Do `ROQ7`'s elevated background IBD tracts with `Erfurt_ME_core` (`I13870`, `I14736`, `I14903`, `I14741`) and `Norwich_1190` concentrate inside the `1,183 cM` `ROQ7 × I14852` `IBD1` regions (co-inherited via `I14852`'s branch) or distribute independently across `ROQ7`'s unshared genome (community endogamy)? Which exact ISOGG/YFull subclade does `ROQ7`'s `Y-DNA E2` occupy?

---

## 2. Competing Hypotheses

- **Module 1 (Norwich placement):**
  - `H_Nor_bridge`: 1190 CE Norwich connects strongly to `Tarrega_West`, `Erfurt_I14852`, and `Erfurt_ME_core` (`>= 15 cM` mean `ancIBD >= 8 cM`), exceeding its sharing with `Tarrega_Iberian` and `Erfurt_EU`, consistent with a shared northern/western French Jewish ancestral pool.
  - `H_Nor_MEcore`: Norwich connects selectively to `Erfurt_ME_core` with low sharing to `Tarrega_West` / `I14852`.
  - `H_Nor_isolate`: Norwich shows uniformly low cross-site sharing across all continental strata despite high internal IBD/ROH.
- **Module 2 (Modern Ashkenazi lineage overlap):**
  - `H_AJ_shared_pool`: Both `ROQ7` (including outside `ROQ7 × I14852`) and `I14852` match living Ashkenazi controls at comparable rates, with overlapping controls driven primarily by shared pre-1306 Western founder haplotypes and elevated exact-locus overlap inside the `1,183 cM` `IBD1` mask.
  - `H_AJ_single_branch`: Living Ashkenazi sharing in `ROQ7` concentrates exclusively on `I14852`-shared tracts with negligible independent matching outside `IBD1`.
- **Module 3 (Admixture timing):**
  - `H_dates_roman_core_med_slav`: Levantine–Mediterranean admixture across all Mediterranean Jewish strata predates 1348 CE by `>= 30` generations (Roman/Late Antiquity), whereas `Erfurt_EU`'s Slavic admixture dates to the early-to-high medieval period (`~15–35` generations before ~1350 CE, consistent with Waldman et al. 2022).
  - `H_dates_andalusian_naf`: `Tarrega_Iberian`'s North African signal dates younger (`< 25` generations before 1348 CE, post-711 CE Islamic Iberia) than Roman-era Levantine–Mediterranean admixture; alternative `H_dates_ancient_naf` places North African input at Roman/Late Antiquity (`>= 30` generations).
- **Module 4 (Triangulation):**
  - `H_tri_paternal_coinh`: `ROQ7`'s `Erfurt_ME_core` tracts disproportionately fall inside `ROQ7 × I14852` `IBD1` windows (`> 33.4%` baseline) and are co-shared by `I14852`.
  - `H_tri_bilateral_endogamy`: `ROQ7`'s `Erfurt_ME_core` tracts occur at comparable density both inside and outside `ROQ7 × I14852`, reflecting bilateral shared founder ancestry in both of `ROQ7`'s parents (`H1`).

---

## 3. Hard Validation Gates

1. **Gate 1 (Norwich BAM QC, damage masking, and internal pedigree):** All `6` `PRJEB55223` BAMs pass `GRCh37` coordinate verification, empirical read-end damage profiling, and terminal `BQ = 2` masking. Clean damage-masked calls on `SB604`, `SB605`, and `SB676` eliminate the `-4.4%` AADR transition bias (`|p0_ti - p0_tv| < 0.015`) while matching `AADR v66.p1` transversions at `> 98%` concordance, and `ancIBD`/`uHMM` recovers the published Norwich 1st-degree sibling cluster (`SB606 × SB671 × SB696`) and `SB604`'s high ROH (`> 200 cM`).
2. **Gate 2 (Modern Ashkenazi positive control):** Imputed diploid `Erfurt_ME_core` reproduces its top modern Ashkenazi sharing rank above `Erfurt_EU`, `Western_Bridge`, and `Tarrega_Iberian`, and `ROQ7` × `I14852` co-shared `IBD1` windows exhibit high exact-segment overlap on living Ashkenazi matches (`Jaccard` / locus overlap significantly above unshared windows).
3. **Gate 3 (`DATES v4010` positive control):** Official `DATES v4010` reproduces a well-fitted exponential LD decay (`NRMSD < 0.7`, `Z > 3`) for `Erfurt_EU` Slavic/Northern European admixture (`~15–40` generations before ~1350 CE, consistent with Waldman et al. 2022) and shows flat/absent Slavic decay on `Erfurt_ME_core` or `Tarrega_Iberian`.
4. **Gate 4 (Public-data boundary & SHA-256 provenance):** Strictly public inputs only (`PRJEB55223`, `PRJEB107193`, `PRJEB53475`, `PRJEB106907`, `AADR v66.p1`, public Gladstein–Hammer `gh_geno`, public Behar 2013 `khazar3`, `1000 Genomes Phase 3`). Zero private genomes, zero private paths, full SHA-256 checksums in `outputs/inputs.tsv`, and sequential BAM cleanup on `geekom`.

---

## 4. Identifiability Bounds

- `DATES v4010` requires substantial admixture fraction (`>= 10–15%`) and well-differentiated proxy sources to achieve tight jackknife SEs; small signals (`3%` East Asian in `Erfurt_EU`, `6–9%` North African in Tàrrega/`Erfurt-ME`) may yield wide SEs or noisy decay (`NRMSD > 0.7`), which will be reported transparently rather than over-interpreted.
- Modern Ashkenazi IBD matches on `ROQ7`'s non-`I14852` haplotypes reflect shared founder haplotypes entering the modern Ashkenazi gene pool; distinguishing direct descent of a Catalan collateral branch from pre-1306 shared Western Jewish founder ancestry requires examining the upper length tail (`>= 12–15 cM`) rather than total `5–8 cM` sharing alone.
- `ROQ7` carries `~0.037×` autosomal / `~0.02×` `chrY` depth (`34` derived `E2` calls across `20,533` ISOGG SNPs); Y-chromosome resolution is bounded by observed read coverage at defining `E2a` vs. `E2b` branch SNPs.
