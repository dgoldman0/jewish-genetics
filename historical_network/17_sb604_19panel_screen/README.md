# `SB604.SG` Formal Validation and Nineteen-Panel Cross-Panel Screen (`17_sb604_19panel_screen`)

Validating the newly recovered 1190 CE Norwich Chapelfield juvenile male **`SB604.SG`** (`Sk 74`, `ENA:PRJEB55223` / `ERR10077611`, `14.17x` autosomal, `7.31x` male `chrX`, `GP >= 0.99 = 99.81%`, `mtDNA J1c5c1`) under Study 10/11/14's exact reserved-marker protocol admits **33** `>= 12 cM` links across `10` medieval Jewish pairs (`main_12cm` candidate panel: `197` links) and **16** `clean_strict` `8–12 cM` links (`exploratory_8cm` candidate panel: `367` links). Beyond tying both previously integrated Norwich burials (`SB605.SG`, `SB676.SG`) into a local three-person cluster with opposite-copy parental inheritance on chromosome 10 (`LLR_1v2 = -1,577.6`) and single-copy sharing on chromosome 2 (`LLR_1v2 = +1,167.2`), `SB604.SG` establishes a new four-person, three-site single-copy chromosome 14 haplotype uniting Norwich (`SB604.SG`), 1348 CE Tàrrega (`ROQ7`), and medieval Erfurt (`I13863.AG.TW`, `I14851.AG`) with `0` transversion conflicts (`LLR_1v2 = +533.6` to `+906.8`). Direct Y-chromosome pileup places `SB604.SG` at basal **`J-ZS4306*`** (`255` derived SNPs, `105` transversions, `0` ancestral SNPs across 18 trunk-to-tip steps; all three daughter clades ancestral), linking in official nineteen-panel tree-projected lineage searches to two single-carrier (`n = 1`) ancient paternal ancestors across the `6,088`-profile archive: **`R1549.SG`** (`136 CE` Monterotondo, Rome, `J-ZS4336`) and **`I22254.AG`** (`650 BCE` Akhziv, Upper Galilee, `J-Y15152`). On the autosomes, screening all **31 medieval Jewish roots** against all **6,058** non-root historical profiles across the nineteen-panel portable release (`25` disjoint partitions; **`187,443` scorable cross-panel pairs**, including four newly added Bronze Age, Iron Age, and Medieval/Early Modern panels extending to `1850 CE` plus transversion-guarded coverage for `ds.minus`/`ss.minus` libraries) recovers **`0`** validated `>= 12 cM` cross-panel autosomal links, with all `17` diploid-audited forward-draw HMM candidate windows rejected by `GP >= 0.99` opposite-homozygote rates.

## Stage 1: `SB604.SG` Deep `YFull` Placement, Reserved-Marker Validation, and 3-Way Diploid Loci

### Deep `YFull` Paternal Resolution (`norwich_SB604.SG.Y.bam`)

Direct template-deduplicated pileup (`MQ >= 30`, `BQ >= 30`, `3 bp` terminal trim) across `6,372` unique GRCh37 SNPs spanning `4,974` nodes from `J` through the `J-P58` subtree ([sb604_yfull_path.tsv](outputs/sb604_yfull_path.tsv), [sb604_yfull_derived_snps.tsv](outputs/sb604_yfull_derived_snps.tsv)) places `SB604.SG` at basal **`J-ZS4306*`**:

- **Complete derived path (`18` steps, `255` derived SNPs, `105` transversions, `1,200` derived reads, `0` ancestral SNPs):** `J` (`91/92`) -> `J1` (`115/121`) -> `J-Z2215` (`8/8`) -> `J-Z2217` (`2/2`) -> `J-L620` (`18/20`) -> `J-PF4816` (`1/1`) -> `J-L136` (`13/13`) -> `J-P58` (`22/23`) -> `J-CTS9721` (uncovered) -> `J-Z643` (`6/6`) -> `J-Z1865` (`6/6`) -> `J-Z1853` (`9/9`) -> `J-Z2331` (`11/11`) -> `J-Y15152` (`2/2`, `16` reads) -> `J-ZS4336` (`2/3`, `16` reads) -> `J-ZS4312` (`2/2`, `8` reads) -> `J-Y6384` (`28/29`, `152` reads, `11` TVs) -> **`J-ZS4306`** (`10/10`, `43` reads, `5` TVs: `ZS4297`, `Y17786`, `ZS4306`, `FT21581`, `ZS4317`, `FT23334`, `FT25006`, `ZS4324`, `ZS4334`, `C151471`).
- **Sibling negative controls and daughter clades:** Every covered sibling branch along the path is ancestral (`J-Z2324` `0/1` der / `15` anc reads; `J-Z18293` `0/4` der / `30` anc reads; `J-Y154827` `0/7` der / `33` anc reads; `J-Z28165` `0/5` der / `42` anc reads), and all three covered daughter clades beneath `J-ZS4306` are ancestral (`J-ZS8615` `0/1` / `7` anc reads; `J-Y139519` `0/2` / `12` anc reads; `J-ZS4326` `0/5` / `34` anc reads).

### Reserved-Marker Parity and Candidate Three-Norwich-Root Panels

Gate 1 reproduced all **`128 / 128`** Study 14 `SB605.SG`/`SB676.SG` `check` and `audit` counts identically on Study 10/11's `rng(1348)` marker split (`medieval_jewish_and_hist_2m.npz`, `147,698` check / `147,213` audit markers), with `SB604.SG` `clean2m` polymorphic check+audit transversion concordance against raw AADR at **`0.8797`** (`n = 46,997`). Scoring all `88` `SB604.SG` `ancIBD >= 8 cM` segments ([sb604_reserved_checks_clean.tsv](outputs/sb604_reserved_checks_clean.tsv), [sb604_reserved_checks_aadr.tsv](outputs/sb604_reserved_checks_aadr.tsv), [sb604_validation_summary.tsv](outputs/sb604_validation_summary.tsv)):

| Callset | Regime | Total `ancIBD` | Eligible (`hard = 0`) | Pass both (`hard = 0`, pairs) | Eligible `clean_strict` | Pass both `clean_strict` (pairs) |
|---|---|---:|---:|---:|---:|---:|
| `clean2m` (primary) | `>= 12 cM` | 45 | 43 | **33** (`10` pairs) | 29 | 23 (`10` pairs) |
| `clean2m` (primary) | `8–12 cM` | 43 | 36 | 20 (`9` pairs) | 27 | **16** (`8` pairs) |
| `aadr_raw` (sensitivity) | `>= 12 cM` | 45 | 43 | 34 (`10` pairs) | 29 | 25 (`10` pairs) |
| `aadr_raw` (sensitivity) | `8–12 cM` | 43 | 36 | 14 (`9` pairs) | 27 | 12 (`9` pairs) |

Admitting all `33` passing `>= 12 cM` links (`18` `SB604 × SB676`, `5` `SB604 × SB605`, `2` `SB604 × ROQ7`, `2` `SB604 × I14897`, and `1` each with `I13863`, `I13867`, `I14736`, `I14851`, `I14852`, and `ROQ4`) and all `16` passing `clean_strict` `8–12 cM` links ([sb604_added_segments.tsv](outputs/sb604_added_segments.tsv)) produces local candidate panels [jewish_norwich3_main_12cm.jsonl](outputs/jewish_norwich3_main_12cm.jsonl) (`197` links, `199` toolkit loci) and [jewish_norwich3_exploratory_8cm.jsonl](outputs/jewish_norwich3_exploratory_8cm.jsonl) (`367` links, `378` toolkit loci), leaving `genetic-networks/current/` untouched.

### Three-Way `GP >= 0.99` Diploid Single-Copy Audit

Gate 2 reproduced Study 14's `chr4` three-site check (`SB676.SG × I14903.AG × ROQ2`: `n99 = 2,602`, `c3 = 0`, `LLR_1v2 = +1,007.81`). Across `26` newly formed three-person loci involving `SB604.SG` ([sb604_3way_diploid_loci.tsv](outputs/sb604_3way_diploid_loci.tsv)), key single-copy and opposite-copy resolutions include:

| Tier | Chr | Overlap (cM) | `A` / `Bridge` / `C` | `n99` | `c3` (`c3_tv`) | `LLR_1v2` (`TV`) | Interpretation |
|---|---:|---|---|---:|---|---|---|
| `main_12cm` | 14 | `38.82–46.38` | `I13863.AG.TW` / `SB604.SG` / `I14851.AG` | 1,747 | **0** (`0`) | **+802.79** (`+165.82`) | Single-copy (Norwich + 2 Erfurt) |
| `main_12cm` | 14 | `37.79–46.38` | `I14851.AG` / `SB604.SG` / `ROQ7` | 2,129 | **0** (`0`) | **+533.57** (`+117.03`) | Single-copy 3-site (Norwich/Erfurt/Tàrrega) |
| `main_12cm` | 14 | `38.82–53.91` | `I13863.AG.TW` / `SB604.SG` / `ROQ7` | 3,599 | 1 (`0`) | **+906.82** (`+165.82`) | Single-copy 3-site triangle (`14.16 cM` 0-OH) |
| `main_12cm` | 10 | `112.07–126.78` | `SB605.SG` / `SB604.SG` / `SB676.SG` | 5,583 | 226 (`48`) | **-1,577.62** (`-315.68`) | Opposite homologs in `SB604.SG` |
| `main_12cm` | 3 | `93.93–138.31` | `I14897.AG.TW` / `SB604.SG` / `SB605.SG` | 15,297 | 571 (`116`) | **-4,130.31** (`-833.14`) | Opposite homologs in `SB604.SG` (`59 cM` vs `55 cM`) |
| `exp8` | 2 | `101.99–113.16` | `SB605.SG` / `SB604.SG` / `SB676.SG` | 4,480 | **0** (`0`) | **+1,167.23** (`+248.99`) | Single-copy Norwich trio |
| `exp8` | 10 | `145.89–154.82` | `I13865.AG` / `SB604.SG` / `SB676.SG` | 2,331 | **0** (`0`) | **+902.68** (`+189.70`) | Single-copy (2 Norwich + Erfurt) |
| `exp8` | 5 | `65.13–75.17` | `I13867.AG` / `SB604.SG` / `SB676.SG` | 4,083 | 3 (`0`) | **+1,065.65** (`+238.63`) | Joins Study 14 `chr5` cluster |
| `exp8` | 9 | `82.61–90.78` | `ROQ7` / `SB604.SG` / `SB605.SG` | 1,730 | 16 (`2`) | **+413.81** (`+92.60`) | `8.04 cM` 0-OH core (2 Norwich + Tàrrega) |

Simultaneous single-copy sharing on chromosome 2 and opposite-copy inheritance on chromosome 10 across `(SB605.SG, SB604.SG, SB676.SG)` aligns with `SB604.SG`'s `295.8 cM` of diploid ROH (`25` tracts `>= 4 cM`), indicating relatedness on both parental sides of `SB604.SG` within the Norwich kin cluster.

## Stage 2: Nineteen-Panel Lineage Projection Including `SB604.SG` and `PRJEB53564`

Running `genetic_network.lineages.report --projection` across all 19 panels (`6,058` non-root profiles, including `106` BAM-recovered `PRJEB53564` Late Antique mtDNA calls) plus `SB604.SG` (`Y = J-ZS4306`, `mt = J1c5c1`) returned **`1,646` cross-panel pair-system matches** and **`508` unique Tier-C lineage-priority pairs** ([stage2_root_lineage_inventory.tsv](outputs/stage2_root_lineage_inventory.tsv), [stage2_cross_panel_lineage_matches.tsv](outputs/stage2_cross_panel_lineage_matches.tsv), [stage2_lineage_summary_by_panel.tsv](outputs/stage2_lineage_summary_by_panel.tsv), [stage2_tier_c_priority_pairs.tsv](outputs/stage2_tier_c_priority_pairs.tsv)). `SB604.SG` shows `0` Y or mtDNA lineage matches against the other `30` medieval Jewish roots ([stage2_sb604_within_jewish_lineage_matches.tsv](outputs/stage2_sb604_within_jewish_lineage_matches.tsv)).

Notable newly added cross-panel uniparental connections (shared branches mark ancestral descent at each clade's coalescent depth without providing an autosomal kinship date):

| System | Medieval Jewish root | Non-root carrier | Panel | Mean date | Shared node (depth, non-root `n`) | Site |
|---|---|---|---|---:|---|---|
| Y | `SB604.SG` (`J-ZS4306`) | `R1549.SG` (`J-ZS4336`) | `roman_italy` | 136 CE | **`J-ZS4336`** (`d = 26, n = 1`) | Monterotondo (Lazio, Rome) |
| Y | `SB604.SG` (`J-ZS4306`) | `I22254.AG` (`J-Y15152`) | `punic_greek_med` | -650 CE | **`J-Y15152`** (`d = 25, n = 1`) | Akhziv (Upper Galilee, Akko) |
| Y | `SB604.SG` (`J-ZS4306`) | `ETR014.AG` + `11` others | `medieval_mediterranean` / Levantine BA | -1870 to 1006 CE | `J-Z2331` (`d = 24, n = 12`) | Chiusi, Tel Megiddo, Hazor, Baq'ah, Alalakh |
| mt *(supp)* | `I13866/67/14741/14903` | `R1557.SG` (`K1a1`) | `roman_italy` | 125 CE | `K1a1` (`n = 3`, `PRJEB53564` BAM) | Urbino Bivio C.M. (Marche) |
| mt *(supp)* | `ROQ7` (`R0a2m`) | `R3685.SG` (`R0a`) | `roman_balkans` | 500 CE | `R0a` (`n = 6`, `PRJEB53564` BAM) | Velić (Split-Dalmatia) |
| mt *(new)* | `I13869.AG` (`H11b1`) | `MJ-13.SG` (`H11b1`) | `iron_age_nw_europe` | -545 CE | `H11b1` (`d = 15, n = 3`, exact) | Kup'evaha (Kharkiv Oblast) |
| mt *(new)* | `I14904.AG` (`T1a1b`) | `GRO013.TW` (`T1a1b`) | `medieval_nw_europe` | 825 CE | `T1a1b` (`d = 17, n = 7`, exact) | Martinikerkhof (Groningen) |

`R1549.SG` (`1.11x` shotgun WGS, `ENA:PRJEB32566`) comes from the same Imperial Roman Monterotondo necropolis as `R1550.SG` (`Italy_Lazio_ImperialRoman_Roman-oLevant`), forming an unbroken three-stop `J-Y15152 -> J-ZS4336 -> J-ZS4306` paternal branch from Iron Age Galilee (`650 BCE`) through Imperial Rome (`136 CE`) to medieval Norwich (`1190 CE`).

## Stage 3: Unified 31-Root × 6,058-Target `Adaptive Kinship 0.2.0` Screen

All **`6,089 / 6,089`** profiles (`5,899` `AADR v66.p1`, `184` Carrión 2026, `6` Tàrrega, `3` damage-masked Norwich `clean2m`) loaded onto the `1,243,531`-site AADR `2M` grid with `0` Carrión polarity flips, `0.9184–0.9292` raw-AADR transversion concordance on all three Norwich roots (`SB604.SG`: `0.9268`), and `0.1498` transversion mismatch on `I14852.AG.TW × ROQ7` ([stage3_gate1_source_integrity.tsv](outputs/stage3_gate1_source_integrity.tsv)). Across all `25` disjoint partitions (`323.8 s` on `geekom`; [stage3_partition_summary.tsv](outputs/stage3_partition_summary.tsv), [stage3_run_provenance.tsv](outputs/stage3_run_provenance.tsv)):

- **Positive and negative controls ([stage3_positive_controls.tsv](outputs/stage3_positive_controls.tsv), [stage3_stability_results.tsv](outputs/stage3_stability_results.tsv)):** Close medieval controls triggered in **`25 / 25`** partitions (`I14850.AG × I14853.AG`, `reg_z = 27.20–34.84`; `I14852.AG.TW × ROQ7`, `reg_z = 9.35–13.51`; `24/25` `stable`, `25/25` coincident `>= 12 cM` HMM). Direct HMM recovered `SB604.SG × SB676.SG` (`25/25`, `20/25` `stable`), `SB604.SG × SB605.SG` (`25/25`, `18/25` `stable`), `SB604.SG × I14897.AG.TW` (`25/25`), `ROQ13 × ROQ2` (`25/25`), and `SB605.SG × SB676.SG` (`25/25`). Within-regional `merged.jsonl` controls triggered at **`594 / 614` (`96.74%`)**, and the `pacific` negative control yielded **`0 / 3,717`** hits (`max SB604.SG z = +0.66`).
- **Cross-panel outcome (`187,443` scorable pairs of `187,798` possible):**
  - **Tier A (`z >= 4.43, r <= 0.95`):** **`0`**.
  - **Tier B (`z >= 3.5, z_tv >= 2.0`):** **`0`**.
  - **Tier B_tv (`anno_minus = 1, z_tv >= 3.0, r_tv <= 0.96`):** **`1`** (`I13867.AG × CAN.017.SG`, `446 CE` Canary Islands, `5,578` TVs, `0 cM` HMM).
  - **20-seed stability `stable` or `joint`:** **`0`**.
  - **Maximum `SB604.SG` cross-panel `reg_z` across all `6,058` targets:** **`+2.06`** (`STR239.AG`, `med_nw_eur_1150_1850`, `z_tv = +1.64`, `0 cM` HMM). Both deep Y-branch matches (`SB604.SG × R1549.SG`, `reg_z = -1.01`; `SB604.SG × I22254.AG`, `reg_z = -0.13`) and `SB604.SG × ETR014.AG` (`reg_z = -0.09`) sit at autosomal null with `0 cM` coincident HMM, consistent with their `~35–60`-generation temporal separation.
- **Gate 5 diploid `GP >= 0.99` opposite-homozygote audit ([stage3_diploid_oh_audit.tsv](outputs/stage3_diploid_oh_audit.tsv), [stage3_deep_followup.tsv](outputs/stage3_deep_followup.tsv)):** All **`17 / 17`** flagged cross-panel windows (`5` coincident `>= 12 cM` forward-draw HMM windows across `4` pairs + `12` `anno_minus` TV-HMM `>= 12 cM` windows) failed diploid opposite-homozygote verification (`17/17` `REJECTED_HIGH_OH`), including `SB604.SG × ETM005.AG` (`2000–1800 BCE` Ebla, Syria, `chr16:99.73–133.81 cM`: `65/602` = `10.80%` all-site OH and `10/140` = `7.14%` TV OH across low `84.9k` overlap), `SB605.SG × APO022.AG` (`1650–1500 BCE` Crete, `12.91%` OH vs `12.08%` background), `I14741.AG.TW × R1557.SG` (`125 CE` Urbino, `12.73%` TV OH vs `10.89%` background), and `SB676.SG × I21850.AG` (`-46 CE` Palermo, reproducing Study 16 Stage 3's rejection).

## Reproduction and Verification

- **Design:** [DESIGN.md](DESIGN.md)
- **Manifest & inputs:** `python3 -B prepare_manifest.py` ([inputs.tsv](outputs/inputs.tsv))
- **Stage 1 (`geekom`):** `stage1_sb604_validation.py`
- **Stage 2 (local):** `python3 -B stage2_lineage_projection_19panel.py`
- **Stage 3 (`geekom`, `adaptive-kinship 0.2.0`):** `stage3_19panel_ak_screen.py`
- **Offline verification:** `python3 -B verify.py`
