# Norwich (`PRJEB55223`) recovery, reserved-marker testing, and network integration

Integrating the two distinct, high-coverage `Pass`-release medieval Jewish burials from Norwich, England (`SB605.SG` and `SB676.SG`, `1150–1250 CE`, `ENA:PRJEB55223`) into the public historical network adds **64 disjoint-reserved-marker-passing IBD segments across 27 pairs** (`25` at `>= 12 cM` and `39` strict `8–12 cM`), doubles the toolkit's three-person historical loci from **3 to 6**, and recovers the first three-site medieval triangle connecting **1200 CE Norwich, 1348 CE Tàrrega, and 14th-century Erfurt** on chromosome 4.

Both portable panels are released alongside the unchanged pinned baselines: [jewish_norwich_main_12cm.jsonl](outputs/jewish_norwich_main_12cm.jsonl) (`381` people, `164` measured links across `84` pairs; exact `reserved-autosomal-ibd1-v1` parity with `jewish.jsonl`) and [jewish_norwich_exploratory_8cm.jsonl](outputs/jewish_norwich_exploratory_8cm.jsonl) (`381` people, `318` measured links across `149` pairs; exact Study 13 parity with `exploratory_8cm.jsonl`). Because Norwich predates both Erfurt (`1291–1347 CE`) and Tàrrega (`1348 CE`), frozen modern starting intervals at Erfurt and Tàrrega step backward in time into Norwich under the existing monotone chronology rules.

Across `9,999` matched reassignments on Study 11's 10 medieval blocks (seed `1348`), adding Norwich to `main` (`+25` `>= 12 cM` links) yields a geometric single-hop increase (`122` to `135` participants at `4 cM`, `+13` against `+9.84` expected, `p = 0.2307`), whereas adding Norwich to `exploratory_8cm` (`+64` links) raises monotone reach from `188` to **`222` living participants** (`+34` against `+19.40` expected, `p = 0.0213`; total `p = 0.0140` at `4 cM` and `p = 0.0044` at `8 cM`). Restricting paths to a single hop produces identical counts (`222`), showing that this reach excess comes from direct 1-hop Erfurt/Tàrrega-to-Norwich links rather than multi-hop walks. At the genotype level (`GP >= 0.99`), all `6 of 6` three-person historical triangles (`3` new Norwich loci + `3` prior loci) show **0 three-way diploid conflicts** across `1,272–5,243` markers each, while `48 of 87` (`34` living Bray participants) 1-hop Bray modern overlaps into Norwich show `0` four-way conflicts and `67 of 87` (`49` participants) favor one shared chromosome copy across both all-site and transversion models. At the same time, diploid auditing exposes opposite-homolog bridges on chromosome 4 (`I14741.AG.TW > I14903.AG > SB676.SG`, `117/1,707` ancient conflicts), showing directly why unphased multi-hop intervals cannot be assumed to trace a single haplotype copy.

## Durable archive, cohort status, and reserved-marker results

All six `PRJEB55223` Norwich genomes in `AADR v66.p1` are accounted for in [norwich_cohort_status.tsv](outputs/norwich_cohort_status.tsv). Two distinct, high-coverage `Pass`-release burials—`SB605.SG` (`4.92x`, F, `mtDNA H5c2`) and `SB676.SG` (`6.20x`, M, `mtDNA H3w`)—enter the measured panels. Two additional `PRJEB55223` burials remain explicitly tracked outside the `Pass`-only measured release: **`SB696.SG`** (`0.32x`, M, `mtDNA U6a1b1b`, `Y = T-Y125274`, `hapConX = [0.01,0.028]`, `AADR ASSESSMENT = Questionable`) is retained as a documented research lead pending a separate investigation of its `Questionable` assessment, and **`SB604.SG`** (`Sk 74`, M, `mtDNA J1c5c1`, `Pass`, `~42 GB` ENA BAM) stays outstanding for recovery after ENA transfer throttling halted download. The remaining two archived genomes, **`SB606.SG`** (`0.16x`, `Sk 75`) and **`SB671.SG`** (`0.19x`, `sk78`), were published by Brace et al. 2022 as distinct skeletal elements (sisters), whereas [Study 05](../../tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/README.md) (Section 1.2) found from raw transversion mismatch ratios (`0.50–0.51`) and `GLIMPSE2`/`uHMM` runs (`3,524–3,538 cM` `IBD2`, `0 cM` `IBD0`) that the archived `PRJEB55223`/`AADR` genomes are genetically identical to `SB605.SG` across all 22 autosomes; both are excluded under the duplicate-skeleton guard.

Rebuilding `SB605.SG` and `SB676.SG` from public `PRJEB55223` BAMs produced `75` SHA-256-verified archive files (`46` ligated `GLIMPSE2` BCFs + `.csi`, `22` merged 34-genome 1240k `ancIBD` HDF5s, and damage-masked `clean2m` calls; [norwich_derived_manifest.tsv](outputs/norwich_derived_manifest.tsv)). Imputation quality on the `1,101,011` autosomal 1240k panel reached `frac_gp99 = 0.9915` (`het = 0.2696`) for `SB605.SG` and `0.9935` (`het = 0.2695`) for `SB676.SG` ([norwich_imputation_qc.tsv](outputs/norwich_imputation_qc.tsv)). Official `ancIBD v0.8` across all `65` Norwich pairs (`SB605.SG` and `SB676.SG` against `te32` plus each other) returned `271` segments `>= 6 cM` (`140` `>= 8 cM`, `44` `>= 12 cM`; [norwich_ancibd_segments.tsv](outputs/norwich_ancibd_segments.tsv)), matching [Study 05](../../tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/README.md) with `0.0000 cM` maximum pair difference.

Every `>= 8 cM` Norwich segment was scored on the exact Study 10/11 `rng(1348)` reserved-marker `check` and `audit` partitions using damage-masked `clean2m` calls (`-q 30 -Q 20`, 4 bp end-trim; [norwich_reserved_checks_clean.tsv](outputs/norwich_reserved_checks_clean.tsv)) alongside `AADR v66.p1` raw calls as a transition-bias control ([norwich_reserved_checks_aadr.tsv](outputs/norwich_reserved_checks_aadr.tsv)). Summary pass counts across the `26` Study 11 eligible medieval burials (`gp99 >= 0.65`) and the two Norwich burials ([norwich_summary_counts.tsv](outputs/norwich_summary_counts.tsv)):

| Callset | Regime | Total `ancIBD` | Eligible (`gp99 >= 0.65`) | Eligible `hard = 0` | Pass both `hard = 0` (pairs) | Eligible `clean_strict = 1` | Pass both `clean_strict = 1` (pairs) |
|---|---|---:|---:|---:|---:|---:|---:|
| `clean2m` (primary) | `>= 12 cM` | 41 | 36 | 36 | **25** (14) | 22 | **17** (11) |
| `clean2m` (primary) | `8–12 cM` | 87 | 74 | 74 | 50 (26) | 56 | **39** (23) |
| `aadr_raw` (control) | `>= 12 cM` | 41 | 36 | 36 | 21 (12) | 22 | 15 (11) |
| `aadr_raw` (control) | `8–12 cM` | 87 | 74 | 74 | 46 (27) | 56 | 38 (25) |

Damage-masked `clean2m` calls recover `4` additional `>= 12 cM` segments (`25` vs `21`) and `4` additional `8–12 cM` unmasked segments (`50` vs `46`) that fail on raw transition-biased `AADR` calls.

Mirroring Study 10 (`jewish.jsonl`, where `122/122` passing `>= 12 cM` `hard = 0` medieval links are admitted, `95` of them `clean = 1`) and Study 13 (`exploratory_8cm.jsonl`, where `8–12 cM` links require `clean_strict = 1`), [build_norwich_panels.py](build_norwich_panels.py) validates every admitted Norwich link directly through `genetic_network.review.tract()`:
- **Main `>= 12 cM` additions (`25` links across `14` pairs; `min_cm = 12`, `reserved-autosomal-ibd1-v1`):** `5` within-Norwich (`SB605.SG × SB676.SG`), `16` Norwich × Erfurt (`11` pairs), and `4` Norwich × Tàrrega (`2` pairs: `SB676.SG × ROQ7` [3] and `SB676.SG × ROQ3` [1]); `17/25` also satisfy `clean_strict = 1`.
- **Exploratory `8–12 cM` additions (`39` links across `23` pairs; `min_cm = 8`, `reserved-autosomal-ibd1-min8cm-v1`):** `4` within-Norwich, `30` Norwich × Erfurt, and `5` Norwich × Tàrrega (`13` newly linked pairs beyond the `14` `>= 12 cM` pairs, giving `64` total links across `27` distinct pairs: `1` within-Norwich, `21` Norwich × Erfurt, `5` Norwich × Tàrrega; [added_norwich_segments.tsv](outputs/added_norwich_segments.tsv)).

## Toolkit locus inventory and 3-way ancient diploid verification

Running `genetic-network-discovery` (`placements`, `loci --junctions 2`, and `calibrate`) across all four panels tracks the structural effect of integrating Norwich ([loci_summary.tsv](outputs/loci_summary.tsv)):

| Panel | People | Measured links | Linked pairs | 3-person loci | Junctions (`<= 2 cM`) | Monotone intervals | Monotone participants | Norwich intervals (`1-hop` / `2-hop`) | Norwich participants |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `main` (`12 cM`) | 379 | 139 | 70 | 1 | 2 | 110 | 122 | 0 (`0/0`) | 0 |
| `norwich_main_12cm` | 381 | 164 | 84 | 1 | 4 | 123 | 135 | 13 (`13/0`) | 17 |
| `exploratory_8cm` | 379 | 254 | 122 | 3 | 31 | 229 | 188 | 0 (`0/0`) | 0 |
| `norwich_exploratory_8cm` | 381 | 318 | 149 | **6** | 54 | 359 | **222** | 130 (`89/41`) | **82** |

In `norwich_exploratory_8cm`, three new three-person historical triangles emerge alongside the three prior Erfurt/Tàrrega triangles. Testing all six triangles—plus two chromosome 4 opposite-copy 2-hop bridges and a chromosome 5 four-burial cluster—directly on `GP >= 0.99` 1240k diploid genotypes ([norwich_loci_triples.tsv](outputs/norwich_loci_triples.tsv), [norwich_ancient_triples_diploid.tsv](outputs/norwich_ancient_triples_diploid.tsv)) separates single-copy sharing from opposite-homolog bridges:

| Category | Chr | Window (cM) | People (`A, bridge B, C`) | `n99` | 3-way `c3` (`ibs0_AC`) | `TV n99` (`c3_tv`) | All-site `LLR_1v2` | TV `LLR_1v2` | Clean core (cM) |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|
| New 3-site triangle | 4 | `27.04–34.88` (`7.84`) | `SB676.SG, I14903.AG, ROQ2` (Norwich × Erfurt × Tàrrega) | 2,602 | **0** (`0`) | 561 (**0**) | **`+1007.81`** | **`+197.29`** | `7.84` |
| New Norwich triangle | 4 | `48.82–57.26` (`8.45`) | `I13862.AG, SB605.SG, I13868.AG` (Erfurt × Norwich × Erfurt) | 2,032 | **0** (`0`) | 457 (**0**) | **`+403.75`** | **`+67.29`** | `8.45` |
| New Norwich triangle | 15 | `75.57–83.21` (`7.64`) | `I13864.AG, SB676.SG, I14736.AG` (Erfurt × Norwich × Erfurt) | 2,247 | **0** (`0`) | 452 (**0**) | **`+970.00`** | **`+215.40`** | `7.64` |
| Prior 2-site triangle | 10 | `102.03–118.43` (`16.40`) | `I13862.AG, I14738.SG, ROQ4` (Erfurt × Erfurt × Tàrrega) | 5,243 | **0** (`0`) | 1,021 (**0**) | `+1617.74` | `+333.34` | `16.40` |
| Prior Erfurt triangle | 3 | `168.42–178.06` (`9.65`) | `I13867.AG, I14740.SG, I14852.AG.TW` | 3,839 | **0** (`0`) | 889 (**0**) | `+1443.19` | `+366.29` | `9.64` |
| Prior Erfurt triangle | 10 | `20.74–29.20` (`8.46`) | `I13865.AG, I14903.AG, I13868.AG` | 1,272 | **0** (`0`) | 239 (**0**) | `+216.73` | `+42.43` | `8.46` |
| Opposite-copy 2-hop bridge | 4 | `27.04–33.00` (`5.96`) | `I14741.AG.TW, I14903.AG, SB676.SG` | 1,707 | **117** (`117`) | 362 (**21**) | **`-711.53`** | **`-130.68`** | `1.51` |
| Opposite-copy 2-hop bridge | 4 | `29.00–33.00` (`4.00`) | `I14741.AG.TW, I14903.AG, ROQ2` | 985 | **61** (`61`) | 212 (**10**) | **`-386.60`** | **`-67.76`** | `1.08` |

Every toolkit three-person triangle—including `chr10:102.03–118.43 cM` (`I13862.AG × I14738.SG × ROQ4`, left open in earlier unphased analyses) and all three newly recovered Norwich triangles—has zero opposite-homozygote conflicts across the full overlap on imputed `GP >= 0.99` diploid genotypes, whereas the chromosome 4 `I14741.AG.TW > I14903.AG > SB676.SG` and `I14741.AG.TW > I14903.AG > ROQ2` bridges carry `61–117` opposite-homozygote conflicts and negative 3-way LLRs. On chromosome 5 (`65.07–73.73 cM`), `SB676.SG × I13867.AG × I14736.AG` likewise shows `0/3,283` conflicts (`0/618` TV, `LLR_1v2 = +940.08`), whereas pairing `I14903.AG` with `I13867.AG` or `I14736.AG` across `SB676.SG` shows a `5.85 cM` zero-conflict segment flanked by `40–41` conflicts in the remaining `~3 cM`, consistent with a recombination breakpoint or partial homolog switch within the window.

## Monotone modern placement under matched reassignment

[run_network_audit.py](run_network_audit.py) reproduced Study 11 (`main` `122` at `4 cM`, `p = 0.2254`) and Study 13 (`exploratory_8cm` `188` at `4 cM`, `p = 0.0935`) identically as Gate 1 and ran `9,999` paired matched reassignments across Study 11's 10 medieval blocks (seed `1348`; [monotone_calibration.tsv](outputs/monotone_calibration.tsv)):

| Min overlap | `main` obs (null, `p`) | `norwich_main_12cm` obs (null, `p`) | Gain `norwich_main - main` (null, `p`) | `exploratory_8cm` obs (null, `p`) | `norwich_exploratory_8cm` obs (null, `p`) | Gain `norwich_exp8 - exp8` (null, `p`) |
|---|---:|---:|---:|---:|---:|---:|
| 4 cM | 122 (110.32, `0.2254`) | 135 (120.16, `0.1956`) | +13 (+9.84, `0.2307`) | 188 (162.56, `0.0935`) | **222** (181.96, **`0.0140`**) | **+34** (+19.40, **`0.0213`**) |
| 6 cM | 105 (92.79, `0.1860`) | 115 (101.24, `0.1918`) | +10 (+8.46, `0.3695`) | 160 (134.90, `0.0604`) | **188** (150.48, **`0.0083`**) | **+28** (+15.58, **`0.0222`**) |
| 8 cM | 90 (74.88, `0.1074`) | 101 (83.72, `0.1078`) | +11 (+8.84, `0.3302`) | 126 (101.02, `0.0290`) | **154** (117.14, **`0.0044`**) | **+28** (+16.12, **`0.0239`**) |

Restricting reassignment reach to 1-hop extensions (`norwich_exploratory_8cm_1hop` and `exploratory_8cm_1hop`) yields the exact same observed counts, null means, and tail probabilities at every threshold (`222`, `+34`, `p = 0.0213` at `4 cM`; `154`, `+28`, `p = 0.0239` at `8 cM`), because every participant reached via a 2-hop path was already counted on its first Erfurt/Tàrrega hop. The incremental reach gain from adding Norwich `8–12 cM` links therefore reflects direct 1-hop Erfurt/Tàrrega-to-Norwich haplotype continuity rather than 2-hop bridge inflation.

## Four-way diploid verification of modern extensions into Norwich

Across `norwich_exploratory_8cm`, `89` direct 1-hop modern intervals reach `SB605.SG` or `SB676.SG` (`87` Bray Ashkenazi pairs plus `2` non-Bray/mixed seeds `S33279` and `S34299`; [norwich_extensions.tsv](outputs/norwich_extensions.tsv)). All `87` Bray 1-hop overlaps were scored on `GP >= 0.99` `GLIMPSE2` diploid genotypes and `BB_bray467_96k.npz` ([norwich_modern_diploid_overlaps.tsv](outputs/norwich_modern_diploid_overlaps.tsv), grouped in [diploid_locus_summary.tsv](outputs/diploid_locus_summary.tsv)). Overall, **`48 of 87`** overlaps (`34` living Bray participants) have `0` four-way conflicts (`c4 = 0`), **`59 of 87`** (`43` participants) meet the stringent screen (`LLR_1v2 > +10`, `LLR_1vs > +10`, `TV LLR_1v2 > 0`, `TV LLR_1vs > 0`, `c4 <= 3`), **`67 of 87`** (`49` participants) favor single-copy inheritance on all four LLR criteria, and **`15 of 87`** reject single-copy inheritance (`LLR_1v2 < 0` or `LLR_1vs < 0`). Key loci with strong single-copy support:

| Tier | Chr | Overlap window (cM) | Norwich × Medieval (`link cM`) | Bray overlaps (`c4 = 0` / strong `c4 <= 3` / reject) | `LLR_1v2` range | `TV LLR_1v2` range | Strong Bray participants |
|---|---:|---|---|---:|---:|---:|---|
| `main` (`>= 12 cM`) | 16 | `5.00–21.00` | `SB605.SG × I13863.AG.TW` (`19.32`) | 4 (`0` / 2 / 0) | `+53.8` to `+72.1` | `+4.9` to `+11.1` | 3 (`B0060, B0085, B0211`) |
| `main` (`>= 12 cM`) | 5 | `65.00–73.73` | `SB676.SG × I14903.AG` (`13.90`) | 3 (`0` / 2 / 0) | `+77.5` to `+97.1` | `+9.8` to `+20.7` | 3 (`B0159, B0314, B0337`) |
| `main` (`>= 12 cM`) | 1 | `39.22–51.00` | `SB605.SG × I13863.AG.TW` (`16.22`) | 1 (`0` / 0* / 0) | `+108.7` | `+23.7` | 2* (`B0077, B0410`; `c4 = 5/158`, `TV c4 = 1/22`) |
| `exp8` (`8–12 cM`) | 4 | `23.39–34.88` | `SB676.SG × ROQ2` (`11.49`) | 25 (**20** / **22** / 1) | `+43.7` to **`+167.1`** | `+0.6` to **`+40.1`** | **14** (incl. `B0038, B0076, B0093, B0142, B0369`) |
| `exp8` (`8–12 cM`) | 4 | `27.04–37.13` | `SB676.SG × I14903.AG` (`10.09`) | 19 (**8** / **10** / **9**) | `-125.9` to **`+124.0`** | `-21.2` to **`+15.4`** | **7** (same `5` + `B0067, B0226`; `9` opposite-copy rejects) |
| `exp8` (`8–12 cM`) | 5 | `65.07–73.73` | `SB676.SG × I13867.AG` (`8.66`) | 14 (**11** / **11** / 1) | `+35.6` to **`+219.4`** | `+11.5` to **`+47.3`** | **7** (`B0022, B0037, B0127, B0159, B0314, B0337, B0407`) |
| `exp8` (`8–12 cM`) | 5 | `65.00–74.48` | `SB676.SG × I14736.AG` (`9.72`) | 1 (**1** / **1** / 0) | **`+205.7`** | **`+38.7`** | 2 (`B0159, B0314`) |
| `exp8` (`8–12 cM`) | 9 | `82.34–89.00` | `SB605.SG × ROQ7` (`8.27`) | 1 (**1** / **1** / 0) | `+21.8` | `+14.0` | 2 (`B0282, B0438`) |
| `exp8` (`8–12 cM`) | 12 | `121.00–132.28` | `SB676.SG × I13867.AG` (`11.51`) | 2 (`0` / 1 / 0) | `+162.1` to `+175.3` | `+20.7` to `+28.4` | 2 (`B0349, B0351`) |
| `exp8` (`8–12 cM`) | 16 | `90.98–101.77` | `SB605.SG × I13865.AG` (`10.79`) | 9 (**7** / **9** / 0) | `+28.5` to **`+160.0`** | `+6.6` to **`+25.6`** | **13** (`B0108, B0112, B0113, B0143, B0149...`) |

The chromosome 4 locus (`23.39–37.13 cM`) aligns directly with [Study 13](../13_exploratory_8cm_panel/README.md)'s cross-site Erfurt–Tàrrega dual-carrier locus (`I14903.AG × ROQ2`, `29.00–35.43 cM`). All five core Bray participants carried by `I14903.AG × ROQ2` (`B0038`, `B0076`, `B0093`, `B0142`, `B0369`) appear among the zero-conflict carriers of both `SB676.SG × ROQ2` and `SB676.SG × I14903.AG` (extending to `16` distinct strong Bray participants across the full `23.39–37.13 cM` span), linking 1200 CE Norwich, 1348 CE Tàrrega, 14th-century Erfurt, and living Ashkenazi participants on a single haplotype copy. In direct contrast, all `9` rejecting overlaps at `SB676.SG × I14903.AG` (`LLR_1v2 = -125.9` to `-79.5`, `c4 = 6–20`) come from the disjoint Bray carriers of `I14903.AG`'s other chromosome 4 copy (shared with Erfurt `I14741.AG.TW`), explaining why unphased multi-hop `IBD1` walks (`I14741.AG.TW > I14903.AG > SB676.SG`) cross between homologs and motivating haplotype-phase-aware review.

### Scope and limits

This study pins its pre-Norwich baseline to the immutable release `genetic-networks/releases/da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f/jewish.jsonl` so results remain reproducible after subsequent catalog updates. Because the frozen modern entries were screened on Erfurt and Tàrrega rather than directly on Norwich, direct dual-carrier testing on Norwich remains a separate future step if modern participants are screened against `SB605.SG` and `SB676.SG` directly. As in Study 13, summed diploid LLRs compare single-copy versus two-copy and separate-copy models at $\epsilon = 0.005$ without modeling linkage disequilibrium, and multi-site haplotype sharing across a medieval founder community indicates shared ancestral segments rather than lineal descent from a particular burial.

## Reproduction and verification

Run the standalone verifier to audit SHA-256 provenance, `75`-file archive manifest hygiene, `genetic_network.review.tract()` checks (`12 cM` and `8 cM`), Gate 1 baselines, `9,999`-draw matched reassignments, and 3-way/4-way diploid tables; add `--rebuild` to reconstruct both panels and replay the full toolkit and reassignment suite byte-for-byte:

```sh
python3 -B verify.py
python3 -B verify.py --rebuild
```
