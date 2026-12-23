# Direct Behar/Bray Modern Screen Against 1190 CE Norwich (`15_norwich_modern_screen`)

Screening all `41,315` locked population-blind Behar (`1,449`) and Bray (`467`) modern pair intervals from [`modern_placement/08_single_seed`](../../modern_placement/08_single_seed/README.md) directly against the rebuilt damage-masked 1190 CE Norwich Chapelfield Jewish genomes (`SB605.SG` and `SB676.SG`, `ENA:PRJEB55223`) recovers **`259` qualifying direct entries** (`104` `SB605.SG`, `155` `SB676.SG`; `+98` above raw AADR `2M`), directly linking **`252 / 467` (`53.96%`)** unrelated Bray Ashkenazi participants to two 1190 CE burials. Pairing these direct Norwich entries with the live [`norwich_release`](../../network_registry/norwich_release/README.md) panels (`norwich_main_12cm` and `norwich_exploratory_8cm`) yields **`46` unique Norwich-involving direct dual-carrier quartets** across **`33` living Bray participants** (`p = 0.0004` under `9,999` 10-block Erfurt/Tàrrega reassignments; `p = 0.0001` under `11`-block reassignments permuting `SB605.SG <-> SB676.SG`), of which **`43 / 46` (`93.5%`)** show `0` four-way `GP >= 0.99` diploid conflicts and **`44 / 46`** pass strict all-site and transversion single-copy support. By contrast, **`0 / 21`** Behar non-Ashkenazi `AA` entries pass `GP >= 0.99` 3-way diploid verification (`LLR_1vs = -34.4` to `-257.7`), highlighting how diploid single-copy auditing and dual-carrier concordance separate genuine medieval Jewish sharing from endogamous array false positives.

## Gate 1 and Gate 2 Parity Controls

Pre-registered gates ([DESIGN.md](DESIGN.md)) passed with exact zero-drift reproduction across both stages ([gate1_parity.tsv](outputs/gate1_parity.tsv), [diploid_polarity_qc.tsv](outputs/diploid_polarity_qc.tsv)):

- **Locked `08_single_seed` modern and historical grids:** Rebuilt `all.tsv` (`41,315` intervals), `previous.tsv`, `windows.tsv`, `both_arrays.npy`, `AA.npz`, `AB.npz`, `BB.npz`, `quality.tsv`, and `map.npz` matched `modern_lock.tsv` and `historical_lock.tsv` 100% by SHA-256 without modifying `modern_placement/`.
- **Exact positive-control entry reproduction:** Scoring `I13863.AG.TW` and `ROQ4` across all `41,315` intervals via the compiled `direct.cpp` kernel reproduced `127/127` (`I13863.AG.TW`) and `60/60` (`ROQ4`) qualifying entries in `modern_placement/08_single_seed/outputs/entries.tsv` with `max_diff = 0.00e+00`.
- **Chromosome-wide `GP >= 0.99` allele-polarity lock:** Mapping `BB.npz` onto `ancibd_h5_38/ch1..22.h5` via `AADR v66.p1` `2M` `.snp` alleles passed `>= 99.0%` homozygote agreement on `I14903.AG`, `SB605.SG`, and `SB676.SG` (`norwich_2_clean_2m.npz`) and allele-frequency correlation `r >= 0.85` on every autosome.
- **Released `norwich_release` baseline parity:** Official `genetic_network placements` on the unchanged `norwich_release` baselines reproduced Study 14's exact `135` (`norwich_main_12cm`) and `222` (`norwich_exploratory_8cm`) monotone participants at `4 cM`.

## Direct Entry Yield, Damage Audit, and Cohort Specificity

Full entry tables and breakdowns appear in [norwich_direct_entries_clean.tsv](outputs/norwich_direct_entries_clean.tsv), [norwich_direct_entries_aadr.tsv](outputs/norwich_direct_entries_aadr.tsv), [clean_vs_aadr_audit.tsv](outputs/clean_vs_aadr_audit.tsv), [norwich_cohort_enrichment.tsv](outputs/norwich_cohort_enrichment.tsv), and [norwich_direct_diploid_3way.tsv](outputs/norwich_direct_diploid_3way.tsv).

- **Damage-masked `clean2m` vs. raw AADR `2M`:** Rebuilding damage-masked genotypes from the `PRJEB55223` BAMs increased qualifying direct entries from `161` (`91` `SB605.SG`, `70` `SB676.SG`; `208` participants) to **`259`** (`104` `SB605.SG`, `155` `SB676.SG`; `285` participants), sharing `92` identical seed–burial calls (`Jaccard = 0.281`, reflecting both damage removal and independent random-read pseudohaploid draws at heterozygous sites). On Bray Ashkenazi (`BB`), `89` entries replicated by both callsets show `61/89` (`68.5%`) positive all-site and transversion 3-way diploid `LLR_1vs` (`53/89` strict `c3 <= 2 & c3_tv == 0`), while `149` `clean2m`-only entries add `47` further all+TV diploid-positive entries (`34` strict, `22` with `c3 = 0`).
- **Bray Ashkenazi enrichment and Behar non-Ashkenazi diploid rejection:** All `238` Bray Ashkenazi (`BB`) entries connect `252 / 467` (`53.96%`) registered Bray participants directly to Norwich (`130` to `SB605.SG`, `160` to `SB676.SG`; `123` participants with `>= 1` all+TV diploid-positive 3-way call; `103` strict; `77` with `c3 = 0`). Across the `1,449` predominantly non-Ashkenazi Behar participants, `0 / 184` `OutOfRegion_Strict_Negative_Control`, `0 / 248` `East_Central_North_Europe`, `0 / 250` `Anatolia_Caucasus_Iran`, and `0 / 67` `Arabia_NorthAfrica_NonJewish` participants qualified, and `0` cross-array `AB` pairs qualified. The `21` Behar `AA` entries (`33` participants, predominantly endogamous `Kalash`, `Palestinian`, `Brahui`, `Sardinian`, `Bedouin`, `altai`, and `NORTH_KANNADI` pairs) failed `GP >= 0.99` 3-way diploid checks in **`21 / 21` cases** (`0/21` `c3 = 0`, median `c3 = 15`, `LLR_1vs = -34.4` to `-257.7`).

| Cohort / grid | Registered participants | Direct Norwich entries | Participants matched | `3`-way `c3 = 0` | `3`-way `LLR_1vs > 0` (all + TV) | Strict `3`-way (`c3 <= 2`, `c3_tv = 0`, all + TV) |
|---|---:|---:|---:|---:|---:|---:|
| Bray Ashkenazi (`BB`, clean + AADR) | 467 | 89 | 127 | 36 (`40.4%`) | 61 (`68.5%`) | 53 (`59.6%`) |
| Bray Ashkenazi (`BB`, `clean2m`-only) | 467 | 149 | 183 | 22 (`14.8%`) | 47 (`31.5%`) | 34 (`22.8%`) |
| **Bray Ashkenazi (`BB`, all clean)** | **467** | **238** | **252 (`53.96%`)** | **58 (`24.4%`)** | **108 (`45.4%`)** | **87 (`36.6%`)** |
| Cross-array (`AB`) | 1,916 | 0 | 0 | 0 | 0 | 0 |
| Behar non-Ashkenazi (`AA`, all clean) | 1,449 | 21 | 33 (`2.28%`) | 0 (`0.0%`) | 0 (`0.0%`) | 0 (`0.0%`) |

## Placement, Matched Reassignment, and Direct Dual-Carrier Concordance

Candidate augmented panels appending all `259` clean direct Norwich entries without modifying existing links or entries are exported inside `outputs/` ([norwich_main_12cm_direct.jsonl](outputs/norwich_main_12cm_direct.jsonl), [norwich_exploratory_8cm_direct.jsonl](outputs/norwich_exploratory_8cm_direct.jsonl)). Full placement, calibration, reach, and 4-way diploid tables sit in [placement_comparison.tsv](outputs/placement_comparison.tsv), [monotone_calibration_direct.tsv](outputs/monotone_calibration_direct.tsv), [norwich_direct_extensions.tsv](outputs/norwich_direct_extensions.tsv), [norwich_participant_reach.tsv](outputs/norwich_participant_reach.tsv), [dual_carrier_norwich_quartets.tsv](outputs/dual_carrier_norwich_quartets.tsv), [dual_carrier_calibration.tsv](outputs/dual_carrier_calibration.tsv), and [norwich_direct_diploid_4way.tsv](outputs/norwich_direct_diploid_4way.tsv).

| Panel variant | Total entries | Participants with entry | Monotone reach (`4 cM`) | `10`-block `p` (`4 cM`) | `11`-block `p` (`4 cM`) | Dual-carrier quartets (Norwich) | Norwich DC `11`-block `p` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `norwich_main_12cm` (released baseline) | 1,566 | 619 | 135 | 0.1956 | 0.1941 | 16 (0) | — |
| `norwich_main_12cm_direct` (candidate) | 1,825 | 641 | 141 (`+6`) | 0.1828 | 0.1809 | 21 (**5**) | 0.0816 |
| `norwich_exploratory_8cm` (released baseline) | 1,566 | 619 | 222 | 0.0140 | 0.0140 | 35 (0) | — |
| `norwich_exploratory_8cm_direct` (candidate) | 1,825 | 641 | **231 (`+9`)** | **0.0126** | **0.0114** | **81 (46)** | **0.0001** |

- **Monotone onward extensions from direct Norwich entries:** Because `SB605.SG` and `SB676.SG` (`1200.0 CE`) predate Erfurt (`1319.0 CE`) and Tàrrega (`1348.0 CE`), monotone backward extensions starting at Norwich step strictly across within-Norwich links (`SB605.SG <-> SB676.SG`), adding `5` intervals (`6` Bray participants) on `main_12cm` (`chr4:48.5–62.7 cM`, `14/norwich/55`) and `8` intervals (`11` participants) on `exploratory_8cm` (`+chr13:58.7–65.0 cM`, `14/norwich/184`). On `GP >= 0.99` 4-way diploid auditing, three Bray within-Norwich pairs carry `0` conflicts (`B0119×B0276` `c4 = 0/162`, `LLR_1v2 = +109.0`; `B0184×B0279` `c4 = 0/236`, `LLR_1v2 = +131.9`; `B0298×B0380` `chr13` `c4 = 0/228`, `LLR_1vs = +110.1`), whereas two `chr13` `Kalash × Kalash` (`AA`) extensions (`S29567`, `S29569`) and one single-carrier Bray `chr4` pair (`S10538`) are rejected (`LLR_1vs = -343.7`, `-340.2`, `-150.7`).
- **Direct vs. indirect participant reach:** In `norwich_exploratory_8cm`, `82` registered participants reached Norwich indirectly via Erfurt or Tàrrega (`56` of whom also match Norwich directly), while direct screening adds **`229` new participants** (`311` total union connected to 1190 CE Norwich, including `277 / 467` = `59.3%` of all Bray Ashkenazi participants).
- **Direct dual-carrier same-locus concordance (`p = 0.0001`):** In `norwich_exploratory_8cm_direct`, `46` unique modern pair seeds qualify directly on **both** a Norwich burial and a Norwich-linked Erfurt, Tàrrega, or other-Norwich burial across a `>= 4 cM` link overlap (`33` unique Bray participants; `0` Behar `AA` pairs):
  - Under `9,999` `10`-block matched reassignments (Norwich fixed): `46` observed vs `15.41` expected (`+30.59`, `p = 0.0004`); `33` vs `14.96` participants (`p = 0.0018`).
  - Under `9,999` `11`-block matched reassignments (also swapping `SB605.SG <-> SB676.SG`): `46` observed vs `8.98` expected (`+37.02`, `p = 0.0001`); `33` vs `9.98` participants (`p = 0.0007`).
- **4-way diploid resolution of all `46` direct dual-carrier quartets:** **`43 / 46` (`93.5%`)** exhibit `0` four-way `GP >= 0.99` conflicts (`46 / 46` have `c4 <= 3`), **`44 / 46` (`95.7%`)** satisfy strict all-site and transversion single-copy criteria, and **`0 / 46`** exhibit opposite-homolog rejection (`LLR_1v2 < 0`).

| Tier | Chr | Overlap (cM) | Norwich × Linked Medieval (`ref`) | Direct DC quartets (`c4 = 0` / strict) | `LLR_1v2` range | `TV LLR_1v2` range | Bray participants |
|---|---:|---|---|---:|---|---|---:|
| `main_12cm` | 1 | `39.22–51.00` | `SB605.SG × I13863.AG.TW` (`14/norwich/12`) | 1 (`0` / `1`) | `+108.7` | `+23.7` | 2 |
| `main_12cm` | 4 | `48.50–62.72` | `SB605.SG × SB676.SG` (`14/norwich/55`) | 2 (`2` / `1`*) | `+109.0` to `+131.9` | `+6.2` to `+19.7` | 4 |
| `main_12cm` | 5 | `65.00–73.73` | `SB676.SG × I14903.AG` (`14/norwich/86`) | 2 (`2` / `2`) | `+87.3` to `+97.1` | `+14.7` to `+20.6` | 3 |
| `exp8` | 4 | `23.39–34.88` | `SB676.SG × ROQ2` (`14/norwich/73`) | **24 (`23` / `23`)** | `+43.7` to `+167.1` | `+0.6` to `+40.1` | **14** |
| `exp8` | 4 | `29.00–37.13` | `SB676.SG × I14903.AG` (`14/norwich/69`) | **9 (`9` / `9`)** | `+71.4` to `+124.0` | `+7.7` to `+15.4` | **6** |
| `exp8` | 5 | `65.07–73.73` | `SB676.SG × I13867.AG` (`14/norwich/82`) | 2 (`2` / `2`) | `+204.5` to `+219.4` | `+31.2` to `+47.3` | 3 |
| `exp8` | 5 | `65.00–74.48` | `SB676.SG × I14736.AG` (`14/norwich/85`) | 1 (`1` / `1`) | `+205.7` | `+38.7` | 2 |
| `exp8` | 9 | `82.34–89.00` | `SB605.SG × ROQ7` (`14/norwich/138`) | 1 (`1` / `1`) | `+21.8` | `+13.9` | 2 |
| `exp8` | 12 | `121.00–132.28` | `SB676.SG × I13867.AG` (`14/norwich/177`) | 1 (`0` / `1`) | `+175.3` | `+20.7` | 2 |
| `exp8` | 16 | `90.98–101.77` | `SB605.SG × I13865.AG` (`14/norwich/221`) | 3 (`3` / `3`) | `+128.7` to `+160.0` | `+17.0` to `+24.5` | 6 |

*\*The two non-strict dual-carrier quartets (`S10545` on `chr4` `SB605×SB676` and `S09951` on `chr4` `SB676×ROQ2`) both have `c4 = 0` (`0/236` and `0/258`) and positive `LLR_1v2` (`+131.9` and `+88.2`, TV `+6.2` and `+21.4`), falling below zero only on `tv_llr_1vs` (`-0.31`) or `llr_1vs` (`-5.31`).*

- **Direct three-site concordance on chromosome 4 (`23.39–37.13 cM`):** Six living Bray Ashkenazi participants (`B0038`, `B0067`, `B0076`, `B0093`, `B0142`, `B0369`) qualify directly on **all three medieval sites** (`1190 CE` Norwich `SB676.SG`, `1348 CE` Tàrrega `ROQ2`, and `14th-century` Erfurt `I14903.AG`) with `0` four-way diploid conflicts across every `SB676 × I14903` (`9/9`) and `SB676 × ROQ2` (`23/24`) quartet. Requiring direct qualification on both ends removes all `9` opposite-homolog `I14903 -> SB676` rejections observed under Study 14's single-origin 1-hop extensions.

## Scope and Governance

- Released panels in [`network_registry/norwich_release/`](../../network_registry/norwich_release/README.md) and `genetic-networks/current/` remain unchanged; [norwich_main_12cm_direct.jsonl](outputs/norwich_main_12cm_direct.jsonl) and [norwich_exploratory_8cm_direct.jsonl](outputs/norwich_exploratory_8cm_direct.jsonl) are staged here as candidate panels. Because `21 / 21` Behar `AA` direct Norwich entries fail `GP >= 0.99` 3-way diploid verification (including `2` `chr13` `Kalash` pairs creating false within-Norwich extensions), any future registry promotion should consider whether to require diploid-checked entries or retain raw population-blind screen parity with explicit diploid flags.
- `SB604.SG` remains un-imputed and outside this screen; summed diploid LLRs assume marker independence without linkage-disequilibrium modeling.

## Reproduction and Verification

```sh
python3 -B verify.py
python3 -B verify.py --rebuild
```
