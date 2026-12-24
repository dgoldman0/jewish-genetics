# Pre-Registered Design: Full-Density `HGDP` Modern Palestinian `.DG` × Nineteen-Panel `Adaptive Kinship 0.2.0` Screen (`19_palestinian_dg_19panel_screen`)

**Date:** 2026-12-23  
**Repository:** `jewish-genetics` (`historical_network/19_palestinian_dg_19panel_screen/`)  
**Status:** Pre-registered design specification

## 1. Objective and Cohort Audit

Prior modern placement ([modern_placement/08_single_seed](../../modern_placement/08_single_seed/README.md) and [Study 18](../18_sb604_19panel_modern_snowball/README.md)) screened `46` modern `HGDP` Palestinian participants only at `~220k`-SNP `Behar/khazar3` array density via modern-pair IBD seeds (`0` active entries in `merged.jsonl`). Inspecting the `49` `Palestinian` `.DG` entries in `AADR v66.p1` `2M` identifies `46` unique individuals (`HGDP00675.DG`–`HGDP00746.DG`, `1.06M` `1240k` SNPs hit per genome) alongside `3` `SGDP` resequencing replicates (`S_Palestinian-1.DG` = `HGDP00722`, `S_Palestinian-2.DG` = `HGDP00725`, `S_Palestinian-3.DG` = `HGDP00737`).

This study screens all `46` unique high-coverage diploid `HGDP` `.DG` Palestinian genomes across the full `1,243,531`-SNP `AADR v66.p1` `2M` grid against all `6,089` historical profiles in the live nineteen-panel portable collection (`genetic-networks/current/` release `ef9e070` + newly promoted `1190 CE` Norwich `SB604.SG`, `280,094` cross-panel pairs) using official `adaptive_kinship 0.2.0`.

## 2. Analytical Protocol (Three-Arm Design)

- **Arm 1 — Whole 19-panel historical network (`25` disjoint partitions, full `1,243,531` SNPs):** All `46` primary `HGDP` `.DG` Palestinian genomes are paired with `25` disjoint regional/temporal partitions covering all `6,089` historical profiles (`280,094` cross-panel pairs): `jewish_panel_105` (combining all `31` medieval Jewish roots and `74` `jewish_only_comparators`) plus all `24` external regional/temporal partitions (`middle_east`, `mediterranean`, `medieval_mediterranean`, `punic_greek_med`, `roman_italy`, `roman_iberia`, `roman_anatolia`, `roman_balkans`, `aegean_anatolia_ba`, `lake_sevan`, `silk_road`, `iron_age_kazakhstan`, `xiongnu_mongolia`, `carpathian_*`, `ia_nw_eur_*`, `med_nw_eur_*`, and the `pacific` Remote Oceanian negative control).
- **Arm 2 — Dedicated medieval Jewish subnet (`77` profiles, full `1,243,531` SNPs):** All `46` primary `HGDP` `.DG` Palestinians + `31` medieval Jewish roots alone (`1,426` cross-pairs), isolating the pure medieval Jewish / modern Palestinian background fit at full `1.24M`-SNP density.
- **Arm 3 — Medieval Jewish subnet + modern Jewish cohorts (array overlap density, `~170k–233k` SNPs):**
  - **Arm 3a (`med_jew_plus_gh272`):** `46` Palestinians + `31` medieval Jewish roots + `272` public modern Ashkenazi (`GH_272`, `232,939` matched `2M` SNPs; `13,938` Palestinian × Jewish pairs).
  - **Arm 3b (`med_jew_plus_behar_jewish`):** `46` Palestinians + `31` medieval Jewish roots + `171` public `Behar/khazar3` pan-diaspora Jewish and Samaritan profiles (`Ashkenazi`, `French`, `Italian`, `Sephardi`, `North African`, `Mizrahi`, `Yemenite`, `Ethiopian`, `Indian`, `Samaritan`; `9,292` Palestinian × Jewish/Samaritan pairs), polarity-verified directly on the `46` identical `HGDP` Palestinians shared between `khazar3` and `AADR 2M`.
- **Native diploid–pseudohaploid scoring:** `adaptive_kinship 0.2.0` evaluates `uint8`-packed `0/1/2` diploid genotypes analytically alongside `0/2` pseudohaploid ancient genotypes (`d = y_i + y_j - 2 y_i y_j`, emitting `0.5 * (log(e) + log(1 - e))` for heterozygotes in `phmm_chr_hs`), fitting cross-validated global structure, `10 cM` regional background rates, forward-draw `12 cM` all-site and transversion HMMs, and `20`-seed marker-selection stability with forward/reverse order replay.
- **Trigger tiers:**
  - **Tier A (primary):** Regional trigger (`trig_reg == 1`) or genome-wide trigger (`trig_gw == 1`), requiring `z_tv >= 2.0` on untreated `anno_minus == 1` libraries.
  - **Tier B (relaxed genome-wide):** `reg_z >= 3.5` and `reg_z_tv >= 2.0` (or `gw_z >= 3.5` and `gw_z_tv >= 2.0`).
  - **Tier B_tv (damage-guarded):** `anno_minus == 1` with `reg_z_tv >= 3.0` and `reg_ratio_tv <= 0.96`.
  - **Tier D (segment-priority deep scan):** Any cross-panel pair with `reg_z >= 2.5` and `reg_z_tv >= 2.0`, plus the top `3` pairs per partition by `reg_z`, enters forward-draw `12 cM` HMM and `20`-seed stability directly so localized single-tract matches below genome-wide `z = 3.5` are audited.
- **Diploid Opposite-Homozygote (`OH`) Audit:** Because all `46` Palestinian genomes carry high-coverage diploid genotypes, every flagged cross-panel HMM window (`>= 12 cM` all-site or transversion, plus exploratory `8–12 cM` on triggered pairs) undergoes an immediate unthinned diploid opposing-homozygote check comparing `0/2` homozygotes inside the window versus outside the window on the same chromosome (all SNPs and transversions). Any lead involving a burial in `ancibd_h5_35` also undergoes `GP >= 0.99` diploid `OH` verification.

## 3. Pre-Registered Validation Gates

- **Gate 1 (Source Integrity & Technical Replicates):** All `46` primary `HGDP` `.DG` Palestinians achieve `>= 85%` call rate and diploid heterozygosity (`12%–35%` across `2M`, indicating non-pseudohaploid calls), the `3` `SGDP` replicate pairs (`S_Palestinian-1/2/3.DG` vs `HGDP00722/725/737.DG`) achieve `>= 99.0%` diploid concordance on `1240k/2M` transversions, and `6,089 / 6,089` historical profiles match Study 17 integrity checks (`0` Carrión flips, Norwich `clean2m` concordance `>= 0.91`).
- **Gate 2 (Built-In Positive & Negative Controls):** Within-Palestinian `HGDP` close-relative controls trigger consistently across all `25 / 25` partitions; within-panel `merged.jsonl` links recover at `>= 95%`; `pacific` (`46 × 120 = 5,520` zero-kinship pairs) yields `0` stable or low-OH hits.
- **Gate 3 (Forward/Reverse Stability Replay & Diploid OH Acceptance):** Stability calls match identically across forward and reverse pair ordering (`0` mismatches). A cross-panel lead is promoted as a candidate biological IBD1 segment only if it shows `in_tv_hom_n >= 30`, `in_tv_oh_pct < 0.5 * out_tv_oh_pct`, `in_oh_pct < 0.5 * out_oh_pct`, and `in_tv_oh_pct <= 2.5%` (consistent with single-copy sharing plus ancient sequencing error).

## 4. Identifiability Bounds

- `Adaptive Kinship` screens for `>= 12 cM` single-copy IBD segments (typically `~1–8` generations of shared descent, or `~30–250` years between a modern participant and an ancient burial, plus rare persistent founder tracts up to `~500–800` years). Ancient Levantine, Roman, or Bronze Age burials separated from living Palestinians by `1,500–4,000+` years (`50–150+` generations) share deep population ancestry without intact `>= 12 cM` IBD segments, yielding an informative specificity and post-1500 CE connectivity test.
- Within-Palestinian relatedness among `HGDP` participants is explicitly tracked so multi-member `HGDP` families are counted once as kin clusters instead of independent samples.
