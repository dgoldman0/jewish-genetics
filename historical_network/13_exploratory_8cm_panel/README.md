# Expanded exploratory 8–12 cM panel and placement calibration

Admitting the 110 already-calibrated medieval 8–12 centimorgan (cM) segments into a separate exploratory panel (`outputs/exploratory_8cm.jsonl`, keeping the main 12 cM network unchanged) separates single-hop placement from dual-carrier concordance even more sharply than the 12 cM network alone.

In **single-hop placement**, the 110 added segments raise monotone reach from 122 (`main`) and 125 (`exploratory_base`) to **188 modern participants** (`+63` over `exploratory_base`), and raise undirected reach from 192 to **251 participants** (`+59`). Paired matched reassignments across the 10 medieval site/stratum/assay blocks (`9,999` draws, seed `1348`) show that most of this single-hop expansion arises from network geometry: expected gains under reassignment are `+49.6` monotone (`p = 0.0830` at `4 cM`, `p = 0.0470` at `8 cM`) and `+57.1` undirected (`p = 0.4177` at `4 cM`).

In **dual-carrier same-locus concordance**, where one frozen modern seed matches both linked medieval burials directly on the same overlapping interval, the 8–12 cM segments more than double observed quartets from **16 to 35** (`+19` against a reassignment gain of `+1.67`, `p = 0.0007`) and expand living Bray participants from **23 to 41** (`+18` against `+2.15`, `p = 0.0007`). Every newly added quartet sits inside movable reassignment blocks (`block size >= 2`), and holding out the high-degree Erfurt hub `I14903.AG` now retains **16 quartets across 7 genomic loci and 18 participants** (`p = 0.0004`, up from 3 loci / `p = 0.0097` in `main`; incremental `+4` non-`I14903` loci, `p = 0.0111`). On archived `GLIMPSE2` diploid genotypes (`GP >= 0.99`), all **19 of 19 newly added quartets** (`5 of 5` new medieval pair-loci, including a second cross-site Tàrrega–Erfurt locus joining `ROQ2` and `I14903.AG` on chromosome 4) favor one shared chromosome copy over both opposite-copy and separate-copy models across all markers and on transversions alone.

## Panel construction and toolkit locus inventory

Starting from the pinned prior exploratory release (`jewish-exploratory.jsonl`, `144` links across `74` pairs), [build_panel.py](build_panel.py) appends every [Study 11](../11_calibration/outputs/catalog.tsv) medieval segment between 8 and under 12 cM that passed both disjoint reserved marker checks (including transversions) alongside the coverage, marker-density, and hard-exclusion filters (`clean = 1`, `hard = 0`, `coverage = 1`, `include = 1`). All **110 qualifying segments** ([added_8cm_segments.tsv](outputs/added_8cm_segments.tsv)) cover **80 medieval pairs**, including **48 previously unlinked pairs** (`8` connecting Tàrrega and Erfurt), yielding [exploratory_8cm.jsonl](outputs/exploratory_8cm.jsonl) (`254` measured links across `122` pairs; main `12 cM` release unchanged at `139` links across `70` pairs).

Running `genetic-network-discovery` directly (`placements`, `calibrate`, and `loci --junctions 2`) quantifies the structural shift across all three panels ([loci_summary.tsv](outputs/loci_summary.tsv)):

| Panel | Measured links | Linked pairs | Toolkit 3-person loci | Partner-switch junctions (`<= 2 cM`) | Monotone extended intervals | Monotone participants | Monotone pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| `main` (`12 cM`) | 139 | 70 | 1 | 2 | 110 | 122 | 103 |
| `exploratory_base` (`+5` cross-era) | 144 | 74 | 1 | 2 | 112 | 125 | 105 |
| `exploratory_8cm` (`+110` medieval `8–12 cM`) | 254 | 122 | 3 | 31 | 229 | 188 | 192 |

The two additional three-person historical loci indexed by `genetic_network.loci` connect `I13867.AG × I14740.SG × I14852.AG.TW` on chromosome 3 (`168.42–178.06 cM`, `9.65 cM`) and `I13865.AG × I13868.AG × I14903.AG` on chromosome 10 (`20.74–29.20 cM`, `8.46 cM`), alongside the previously known `ROQ4 × I13862.AG × I14738.SG` locus on chromosome 10 (`16.40 cM`).

## Single-hop placement under matched reassignment

[run_calibration.py](run_calibration.py) ran `genetic_network calibrate` on all three panels (`9,999` draws, seed `1348`, Study 11 [blocks.tsv](../11_calibration/outputs/blocks.tsv)) and computed paired per-draw incremental gains (`expanded - main` and `expanded - exploratory_base`) using identical permutations. Baseline checks reproduced Study 11 (`main` `122` at `4 cM`, `upper_tail = 0.2254`; `exploratory_base` `125`) and [Study 14](../../modern_placement/14_dual_carrier_placement/README.md) (`main` undirected `192`, `p = 0.0445`) identically.

### Monotone single-hop reach ([monotone_calibration.tsv](outputs/monotone_calibration.tsv))

| Minimum overlap | `main` obs (null, `p`) | `exploratory_base` obs (null, `p`) | `exploratory_8cm` obs (null, `p`) | Gain `8cm - base` obs (null, `p`) |
|---|---:|---:|---:|---:|
| 4 cM | 122 (110.32, `0.2254`) | 125 (112.96, `0.2253`) | 188 (162.56, `0.0935`) | +63 (+49.60, `0.0830`) |
| 5 cM | 117 (102.06, `0.1571`) | 120 (104.69, `0.1578`) | 181 (150.48, `0.0365`) | +61 (+45.79, `0.0457`) |
| 6 cM | 105 (92.79, `0.1860`) | 108 (95.59, `0.1886`) | 160 (134.90, `0.0604`) | +52 (+39.31, `0.0574`) |
| 7 cM | 100 (82.16, `0.1013`) | 100 (82.45, `0.1045`) | 142 (115.80, `0.0302`) | +42 (+33.35, `0.0977`) |
| 8 cM | 90 (74.88, `0.1074`) | 90 (75.16, `0.1130`) | 126 (101.02, `0.0290`) | +36 (+25.86, `0.0470`) |
| 10 cM | 70 (57.52, `0.1672`) | 70 (57.52, `0.1672`) | 74 (61.13, `0.1619`) | +4 (+3.62, `0.5065`) |
| 12 cM | 35 (31.69, `0.3010`) | 35 (31.69, `0.3010`) | 35 (31.69, `0.3010`) | 0 (0.00, `1.0000`) |

### Undirected single-hop reach ([undirected_calibration.tsv](outputs/undirected_calibration.tsv))

| Minimum overlap | Full `main` obs (null, `p`) | Full `exploratory_8cm` obs (null, `p`) | Full gain obs (null, `p`) | Holdout `I14903` `exploratory_8cm` obs (null, `p`) | Holdout gain obs (null, `p`) |
|---|---:|---:|---:|---:|---:|
| 4 cM | 192 (161.63, `0.0445`) | 251 (218.69, `0.0198`) | +59 (+57.06, `0.4177`) | 197 (180.46, `0.1114`) | +68 (+56.20, `0.0531`) |
| 6 cM | 167 (137.33, `0.0301`) | 216 (183.75, `0.0110`) | +49 (+46.42, `0.3771`) | 163 (147.82, `0.1235`) | +56 (+45.10, `0.0684`) |
| 7 cM | 159 (123.49, `0.0114`) | 200 (161.89, `0.0022`) | +41 (+38.40, `0.3696`) | 149 (128.51, `0.0355`) | +49 (+38.27, `0.0630`) |
| 8 cM | 141 (113.18, `0.0202`) | 176 (144.40, `0.0064`) | +35 (+31.21, `0.3132`) | 125 (109.80, `0.0789`) | +36 (+30.53, `0.2292`) |

In both monotone and undirected single-hop modes, the paired incremental gain tracks the null expectation closely (`+59` observed against `+57.1` expected undirected at `4 cM`, `p = 0.4177`; `+63` against `+49.6` monotone at `4 cM`, `p = 0.0830`), with borderline incremental signal restricted to intermediate monotone thresholds (`5 cM` `p = 0.0457`, `8 cM` `p = 0.0470`). Single-hop reach therefore remains unsuitable on its own as a carrier-specific placement criterion.

## Dual-carrier same-locus concordance and hub holdouts

Requiring the same frozen modern seed to match *both* linked medieval burials on their overlapping interval changes the picture substantially ([dual_carrier_sensitivity.tsv](outputs/dual_carrier_sensitivity.tsv), [dual_carrier_trios.tsv](outputs/dual_carrier_trios.tsv)). The 110 added segments introduce **19 new concordant quartets** spanning **5 new medieval pair-loci** and **18 additional Bray participants**, all inside movable reassignment blocks (`block size >= 2`).

| Scenario | `main` trios / loci / parts (`p` trios) | `exploratory_8cm` trios / loci / parts (`p` trios / loci) | Paired gain `8cm - main` trios (null, `p`) | Paired gain loci (null, `p`) | Paired gain parts (null, `p`) |
|---|---|---|---:|---:|---:|
| `any_chrom_control` | 51 / 31 / 72 (`0.1863`) | 75 / 33 / 89 (`0.0236` / `0.1852`) | +24 (+14.63, `0.1223`) | +2 (+6.54, `0.9855`) | +17 (+15.05, `0.3498`) |
| `full_4cm` | 16 / 9 / 23 (`0.0002`) | **35 / 11 / 41** (`0.0001` / `0.0001`) | **+19** (+1.67, **`0.0007`**) | +2 (+0.79, `0.1825`) | **+18** (+2.15, **`0.0007`**) |
| `full_8cm` | 15 / 8 / 22 (`0.0003`) | **28 / 10 / 34** (`0.0001` / `0.0001`) | **+13** (+1.27, **`0.0087`**) | +2 (+0.71, `0.1555`) | **+12** (+1.72, **`0.0093`**) |
| `movable_4cm` | 15 / 8 / 21 (`0.0003`) | **34 / 10 / 39** (`0.0001` / `0.0001`) | **+19** (+1.67, **`0.0007`**) | +2 (+0.79, `0.1825`) | **+18** (+2.15, **`0.0007`**) |
| `holdout_I14903_all` | 3 / 3 / 6 (`0.0097`) | **16 / 7 / 18** (`0.0004` / `0.0004`) | **+13** (+1.37, **`0.0110`**) | **+4** (+0.72, **`0.0111`**) | **+12** (+1.76, **`0.0110`**) |
| `holdout_I14903_movable` | 2 / 2 / 4 (`0.0307`) | **15 / 6 / 16** (`0.0006` / `0.0006`) | **+13** (+1.37, **`0.0110`**) | **+4** (+0.72, **`0.0111`**) | **+12** (+1.76, **`0.0110`**) |
| `holdout_I14741_movable` | 7 / 6 / 13 (`0.0002`) | **23 / 8 / 26** (`0.0001` / `0.0003`) | **+16** (+1.38, **`0.0032`**) | +2 (+0.66, `0.1473`) | **+13** (+1.72, **`0.0033`**) |
| `holdout_I13863_movable` | 12 / 6 / 16 (`0.0002`) | **31 / 8 / 34** (`0.0001` / `0.0004`) | **+19** (+1.87, **`0.0014`**) | +2 (+0.90, `0.2057`) | **+18** (+2.53, **`0.0014`**) |
| `holdout_I14850_movable` | 13 / 6 / 18 (`0.0024`) | **32 / 8 / 37** (`0.0001` / `0.0012`) | **+19** (+1.59, **`0.0005`**) | +2 (+0.74, `0.1590`) | **+19** (+2.09, **`0.0005`**) |
| `holdout_I14903_I14741_all` | 3 / 3 / 6 (`0.0069`) | **13 / 5 / 13** (`0.0014` / `0.0015`) | +10 (+1.01, `0.0646`) | +2 (+0.50, `0.0958`) | +7 (+1.20, `0.0646`) |

Two structural properties explain the difference between the full-panel bin count (`+2` 10 cM bins, `p = 0.1825`) and the `I14903.AG`-holdout bin count (`+4` 10 cM bins, `p = 0.0111`). First, 3 of the 5 newly added medieval pair-loci (`I14903.AG × ROQ2` on `chr4:20`, `I13867.AG × I14741.AG.TW` on `chr6:60`, and `I13867.AG × I14847.SG` on `chr6:110`) fall inside 10 cM bins already occupied by a different medieval pair in `main`, adding distinct medieval pairs and disjoint modern carriers in the same genomic regions while leaving only `chr1:80` and `chr5:140` as brand-new 10 cM bins. Second, 4 of the 5 newly added pair-loci (`13` of `19` new quartets) do not involve `I14903.AG`, substantially reducing the hub sensitivity noted in [Study 14](../../modern_placement/14_dual_carrier_placement/README.md).

## Diploid single-copy verification of all 19 newly added quartets

Using [run_diploid_audit.py](run_diploid_audit.py) (which invokes Study 14's read-only `diploid_check.py` with the shotgun-to-capture HDF5 aliases `I14738.SG -> I14738.AG`, `I14740.SG -> I14740.AG`, and `I14847.SG -> I14847.AG`), all 35 quartets were scored on `GP >= 0.99` `GLIMPSE2` genotypes and the archived Bray array (`BB_bray467_96k.npz`). Polarity alignment across all 8 chromosomes matched Study 14 (`i14903_agreement = 0.9972–1.0000`, Bray-to-1000G `af_correlation = 0.886–0.903`, [polarity.tsv](outputs/polarity.tsv)), and all `16 of 16` main quartets reproduced Study 14 identically across all 26 columns ([diploid.tsv](outputs/diploid.tsv)).

Every newly added `8–12 cM` quartet (`19 of 19`, `5 of 5` new medieval pair-loci) had `0` medieval opposite homozygotes (`ibs0_ab = 0`) and favored one shared copy over both two-copy (`LLR_1v2`) and separate-copy (`LLR_1vs`) models across all markers and across transversions alone:

| Chr | Overlap (cM) | New medieval pair | New quartets (Bray IDs) | `n99` | 4-way `IBS0` (`c4`) | Clean core | All-site `LLR_1v2` | TV `LLR_1v2` (`TV n99`, `c4`) | Bray `0`-conflict (`/467`, median) |
|---:|---|---|---|---:|---|---:|---:|---:|---:|
| 1 | `81.99–91.00` (`9.01`) | `I13865.AG × I14741.AG.TW` | 1 (`B0132, B0290`) | 121 | `0` | `9.01 cM` | `+102.12` | `+21.48` (`27`, `0`) | 8 (`15.0`) |
| 4 | `29.00–35.43` (`6.43`) | `I14903.AG × ROQ2` (Erfurt × Tàrrega) | 6 (`B0038, B0067, B0076, B0093, B0142, B0369`) | 145–147 | `0` (`2/6`), `1` (`3/6`), `2` (`1/6`; right edge) | `5.81–6.43 cM` | `+50.01` to `+79.94` | `+9.17` to `+15.89` (`28–29`, `0` on `6/6`) | 12 (`15.0`) |
| 5 | `144.25–153.00` (`8.75`) | `I14738.SG × I14740.SG` | 1 (`B0186, B0250`) | 200 | `0` | `8.75 cM` | `+83.64` | `+10.13` (`43`, `0`) | 2 (`19.0`) |
| 6 | `67.14–76.04` (`8.90`) | `I13867.AG × I14741.AG.TW` | 2 (`B0183, B0374, B0463`) | 242–244 | `0` (`1/2`), `1` (`1/2`; left edge) | `8.42–8.90 cM` | `+105.93` to `+106.36` | `+26.30` to `+31.35` (`42`, `0` on `2/2`) | 3 (`24.0`) |
| 6 | `116.83–125.00` (`8.17`) | `I13867.AG × I14847.SG` | 9 (`B0203, B0252, B0265, B0310, B0343, B0348`) | 331–334 | `0` (`6/9`), `1` (`3/9`; left edge `B0343`) | `8.13–8.17 cM` | `+173.75` to `+209.35` | `+10.11` to `+17.84` (`57`, `0` on `6/9`, `1` on `3/9`) | 7 (`30.0`) |

In [breakpoints.tsv](outputs/breakpoints.tsv), every 4-way conflict among the 19 new quartets lies within `0.04–0.61 cM` of an interval endpoint, leaving unbroken zero-conflict cores of `5.81–9.01 cM`. Two loci carry particular structural context:

- **Cross-site Tàrrega–Erfurt concordance (`I14903.AG × ROQ2`, chromosome 4):** Adds a second cross-site dual-carrier locus alongside `ROQ7 × I14852.AG.TW` (chromosome 1), linking Tàrrega-Iberian `ROQ2` and Erfurt-ME `I14903.AG` through movable reassignment blocks across 5 living Bray participants (`0` transversion conflicts on all 6 quartets). Those 5 participants are disjoint from the 6 Bray participants matching `I14741.AG.TW × I14903.AG` on the partially overlapping `22.65–33.00 cM` window.
- **Contiguous partner switch on chromosome 5 (`I14738.SG × I14740.SG`):** Only `B0186` and `B0250` have zero conflicts across all `467` Bray participants (`0 of 465` outside them, background median `19.0`), and `B0186` also carries the adjacent `main` `I14740.SG × I14850.AG` quartet (`135.01–145.00 cM`).

### Scope and limits

These findings support retaining [exploratory_8cm.jsonl](outputs/exploratory_8cm.jsonl) as an expanded exploratory panel for **dual-carrier same-locus concordance** and multi-carrier locus inspection, while keeping the main `12 cM` release unchanged and treating single-hop extensions as uncalibrated screening leads. Summed log-likelihood ratios across linked sites compare relative single-copy versus two-copy fit under $\epsilon = 0.005$ without modeling linkage disequilibrium, and shared medieval haplotypes in a founder community leave direct lineal descent from a particular burial unresolved.

## Reproduction and verification

Run the standalone verifier locally to audit SHA-256 provenance, hygiene, Gate 1 baselines, reassignment tables, and diploid checks; add `--rebuild` to reconstruct `exploratory_8cm.jsonl` and replay `genetic-network-discovery` plus all `9,999` matched reassignments byte-for-byte:

```sh
python3 -B verify.py
python3 -B verify.py --rebuild
```
