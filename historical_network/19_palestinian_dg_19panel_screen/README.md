# Full-Density `HGDP` Modern Palestinian `.DG` × Nineteen-Panel, Medieval Jewish, and Modern Jewish `Adaptive Kinship 0.2.0` Screen (`19_palestinian_dg_19panel_screen`)

**Repository track:** `historical_network/19_palestinian_dg_19panel_screen`  
**Pre-registered design:** [DESIGN.md](DESIGN.md)  
**Toolkit version:** `adaptive_kinship 0.2.0` (`implementation_sha256 = cb18c39fc383db449cf0b56066a0f7127d35de26dff38e3e89dc31dd3771acdf`)

## Summary of Findings

Inspecting all `49` `Palestinian` `.DG` entries in `AADR v66.p1` `2M` (`1,243,531` SNPs) isolates **`46` unique modern Palestinian high-coverage whole-genome diploid profiles** (`HGDP00675.DG`–`HGDP00746.DG`, `94.6%–95.6%` call rate, `14.1%–17.5%` diploid heterozygosity) alongside **`3` `SGDP` resequencing duplicates** (`S_Palestinian-1.DG` = `HGDP00722`, `S_Palestinian-2.DG` = `HGDP00725`, `S_Palestinian-3.DG` = `HGDP00737`), retained in Gate 1 as technical replicate controls (`99.977%–99.981%` diploid transversion concordance across `~278k` transversions).

Screening all `46` unique diploid Palestinian genomes via official `adaptive_kinship 0.2.0` (native analytical diploid-to-pseudohaploid mismatch modeling, `10 cM` cross-fitted regional backgrounds, `20`-seed stability, and unthinned diploid opposing-homozygote auditing) across the whole `19`-panel historical release (`6,089` profiles including `SB604.SG`), the dedicated `31`-root medieval Jewish subnet, and combined medieval + modern Jewish cohorts (`272` `GH_272` Ashkenazi and `171` `Behar/khazar3` pan-diaspora Jewish and Samaritan profiles) yields a uniform null for recent `>= 8–12 cM` biological IBD1 sharing alongside full recovery of built-in positive controls:

- **Whole `19`-panel historical network (Arm 1, full `1.24M` SNPs, `25` disjoint partitions, `280,002` scored pairs):** `0` Tier A triggers, `0` Tier B triggers, `0` Tier B_tv triggers, `0` `20`-seed `stable` segments, and `0` low-OH diploid IBD1 windows ([partition_summary.tsv](outputs/partition_summary.tsv), [diploid_oh_audit.tsv](outputs/diploid_oh_audit.tsv)). Exhaustive pair-by-pair `Adaptive Kinship` HMM across all `28,336` pairs in the core Jewish, Levantine, Mediterranean, and negative-control partitions (`jewish_panel_105`, `middle_east`, `mediterranean`, `medieval_mediterranean`, `pacific`) yields `0` low-OH segments ([stage2_exhaustive_hmm_summary.tsv](outputs/stage2_exhaustive_hmm_summary.tsv), [stage2_exhaustive_hmm_hits.tsv](outputs/stage2_exhaustive_hmm_hits.tsv)). All four HMM candidate windows audited across Stage 1 and Stage 2 (`VK144.SG` Oxford `6.69%` TV OH; `I7423.AG` Granada `12.68%` TV OH; `MA2196.SG` Kalehöyük `7.09%` TV OH; `VK482.SG` Salme `5.39%` TV OH) match unrelated chromosome backgrounds (`7%–11%` OH) and reject as high-OH false segments (`4/4 REJECTED_HIGH_OH`).
- **Dedicated medieval Jewish subnet (Arm 2, full `1.24M` SNPs, `46 × 31 = 1,426` exhaustive HMM pairs):** `0` triggers and `0` coincident `>= 12 cM` or `8–12 cM` HMM segments (`max reg_z = +1.55`, `HGDP00729.DG × I14901.AG`, `0.0 cM` HMM).
- **Medieval Jewish subnet + modern Jewish cohorts (Arms 3a and 3b, exhaustive HMM at `233k` and `155k` overlapping `2M` SNPs):** `0` triggers and `0` coincident `>= 12 cM` or `8–12 cM` HMM segments across all `13,938` pairs in `arm3a_med31_plus_gh272` (`46` Palestinians × `31` medieval Jews + `272` `GH_272` Ashkenazi, `max reg_z = +1.48`) and all `9,292` pairs in `arm3b_med31_plus_behar_jew171` (`46` Palestinians × `31` medieval Jews + `171` Behar/khazar3 Jewish and Samaritan profiles, `max reg_z = +1.59`).
- **Built-in positive and negative controls:** Every control tier performed as expected:
  - `8–11` within-Palestinian `HGDP` close relative pairs triggered in `28 / 28` Stage 1 runs (`reg_z = 5.04–13.95`, led by `HGDP00688 × HGDP00727`, `HGDP00682 × HGDP00723`, and `HGDP00678 × HGDP00735`; [palestinian_within_relatives.tsv](outputs/palestinian_within_relatives.tsv)).
  - `531 / 555` (`95.7%`) within-regional `merged.jsonl` historical controls triggered across the `24` external partitions (`40/40` `pacific`, `36/36` `roman_iberia`, `26/26` `punic_greek_med`, `22/22` `roman_italy`, `15/16` `middle_east`, `11/11` `medieval_mediterranean`, `5/5` `mediterranean`).
  - **Live modern Levantine cross-cohort benchmark (Arm 3c, `46 × 208 = 9,568` exhaustive HMM pairs against Behar modern non-Jewish Levantine and North African controls):** Immediately recovered a `25.02 cM` (`chr2:114.63–139.65 cM`) diploid-diploid IBD1 segment between Palestinian `HGDP00685.DG` and modern Jordanian `KH_Jordan485` (`6/751 = 0.799%` all-site OH vs `11.027%` background; `0/141 = 0.000%` transversion OH vs `11.149%` background; `CANDIDATE_LOW_OH`), validating end-to-end sensitivity for single isolated `>= 12 cM` cross-cohort segments even at `reg_z = +1.83`.
  - **Negative control (`pacific`):** `0 / 5,520` hits across both Stage 1 and Stage 2 exhaustive HMM (`max reg_z = +1.37`).

These results distinguish deep shared Levantine and Mediterranean population ancestry (`~50–150+` generations) from recent genealogical IBD1 sharing (`>= 8–12 cM`, typically `~1–10` generations or rare bottleneck-amplified founder copies). Within the exact same pipeline that recovers close within-Palestinian relatives and a single `25.0 cM` Palestinian–Jordanian tract at `0/141` transversion OH, the `46` modern `HGDP` Palestinian genomes show zero `>= 8–12 cM` IBD1 connections to either the `6,089`-profile historical release (which remains sparse in post-1500 CE Levantine burials) or the `31` medieval and `443` modern Jewish and Samaritan genomes tested.

---

## Validation Gates

All pre-registered source integrity and polarity checks passed ([gate1_source_integrity.tsv](outputs/gate1_source_integrity.tsv)):

| Check | Observed Value | Threshold | Status |
|---|---|---|---|
| `hgdp_46_palestinians_call_het` | `cr = 0.9464..0.9558`; `het = 0.1405..0.1747` | `cr >= 0.85`; `het in [0.12, 0.35]` | PASS |
| `sgdp_replicate_S_Palestinian-1.DG_vs_HGDP00722.DG` | `tv_conc = 0.99977`, `tv_oh = 0.00018` (`n = 278,577`) | `tv_conc >= 0.990`, `tv_oh <= 0.002` | PASS |
| `sgdp_replicate_S_Palestinian-2.DG_vs_HGDP00725.DG` | `tv_conc = 0.99981`, `tv_oh = 0.00016` (`n = 278,417`) | `tv_conc >= 0.990`, `tv_oh <= 0.002` | PASS |
| `sgdp_replicate_S_Palestinian-3.DG_vs_HGDP00737.DG` | `tv_conc = 0.99980`, `tv_oh = 0.00018` (`n = 278,167`) | `tv_conc >= 0.990`, `tv_oh <= 0.002` | PASS |
| `norwich_clean2m_vs_raw` (`SB604`, `SB605`, `SB676`) | `0.9268`, `0.9292`, `0.9184` | `>= 0.91` | PASS |
| `carrion_2026_alignment` | `711,580` SNPs, `0` flips | `>= 700k` SNPs, `0` flips | PASS |
| `behar_khazar3_46_palestinians_vs_2m` | `n = 46`, `155,282` SNPs, `mean = 0.99992`, `min = 0.99984` | `n = 46`, `min >= 0.990` | PASS |
| Forward / reverse stability replay (Stage 1) | `0` mismatches across all `28` runs | `0` mismatches | PASS |

---

## Stage 2 Exhaustive Pair-by-Pair `Adaptive Kinship` HMM Summary

Running official `adaptive_kinship.segment.run_pair_hmm` across every pair in each arm (zero genome-wide `z` pre-filter; `62,560` pairs total in `179.3 s` on `geekom`; [stage2_exhaustive_hmm_summary.tsv](outputs/stage2_exhaustive_hmm_summary.tsv)):

| Arm | Targets | Markers (`TVs`) | Pairs HMM-Scored | Coinc `>=12 cM` | Low-OH `>=12 cM` | Coinc `8–12 cM` | Low-OH `8–12 cM` | Top Pair (`reg_z`, `z_tv`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `arm2_medieval_jewish_31` | 31 | 739,592 (`162,605`) | 1,426 | 0 | **0** | 0 | **0** | `HGDP00729 × I14901.AG` (`+1.55`, `+0.78`) |
| `arm3a_med31_plus_gh272` | 303 | 223,149 (`39,169`) | 13,938 | 0 | **0** | 0 | **0** | `HGDP00737 × I14851.AG` (`+1.48`, `+0.79`) |
| `arm3b_med31_plus_behar_jew171` | 202 | 152,432 (`26,734`) | 9,292 | 0 | **0** | 0 | **0** | `HGDP00692 × KH_eth_jew1` (`+1.59`, `+1.37`) |
| `arm3c_behar_levant_nafr208` *(ctrl)* | 208 | 152,339 (`26,731`) | 9,568 | 1 | **1** | 0 | 0 | `HGDP00685 × KH_Jordan485` (`+1.83`, `+0.90`; `25.0 cM`, `0/141` TV OH) |
| `arm1_exh_jewish_panel_105` | 105 | 772,377 (`170,099`) | 4,784 | 1 | **0** | 0 | — | `HGDP00725 × LEO104.AG` (`+1.55`, `+1.76`) |
| `arm1_exh_middle_east` | 137 | 773,875 (`164,977`) | 6,302 | 0 | **0** | 0 | — | `HGDP00678 × I21113.AG` (`+1.56`, `+0.85`) |
| `arm1_exh_mediterranean` | 85 | 758,535 (`164,087`) | 3,910 | 0 | **0** | 0 | — | `HGDP00740 × I10270.AG` (`+1.42`, `+0.03`) |
| `arm1_exh_medieval_mediterranean` | 170 | 774,417 (`167,917`) | 7,820 | 1 | **0** | 0 | — | `HGDP00692 × LP115_5.TW` (`+2.08`, `+1.63`) |
| `arm1_exh_pacific` *(neg ctrl)* | 120 | 716,242 (`155,187`) | 5,520 | 0 | **0** | 0 | — | `HGDP00746 × I25188.AG` (`+1.37`, `+0.64`) |

---

## Reproducibility and Files

- **Design:** [DESIGN.md](DESIGN.md)
- **Stage 1 whole-network + three-arm script (`geekom`):** [run_palestinian_19panel_ak.py](run_palestinian_19panel_ak.py)
- **Stage 2 split Behar + exhaustive HMM script (`geekom`):** [run_palestinian_stage2_exhaustive_hmm.py](run_palestinian_stage2_exhaustive_hmm.py)
- **Standalone offline verifier:** [verify.py](verify.py) (`python3 -B verify.py`)
- **Public input provenance:** [outputs/inputs.tsv](outputs/inputs.tsv) (`13` public datasets, SHA-256 verified)
- **Outputs (`outputs/`):**
  - [gate1_source_integrity.tsv](outputs/gate1_source_integrity.tsv)
  - [run_provenance.tsv](outputs/run_provenance.tsv)
  - [partition_summary.tsv](outputs/partition_summary.tsv)
  - [cross_panel_candidates.tsv](outputs/cross_panel_candidates.tsv)
  - [palestinian_within_relatives.tsv](outputs/palestinian_within_relatives.tsv)
  - [stability_results.tsv](outputs/stability_results.tsv)
  - [diploid_oh_audit.tsv](outputs/diploid_oh_audit.tsv)
  - [stage2_exhaustive_hmm_summary.tsv](outputs/stage2_exhaustive_hmm_summary.tsv)
  - [stage2_exhaustive_hmm_hits.tsv](outputs/stage2_exhaustive_hmm_hits.tsv)
