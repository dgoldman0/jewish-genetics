# Design: Expanded Exploratory 8–12 cM Medieval Panel and Calibrated Placement Evaluation

## Scope and Hypothesis

[Study 11](../11_calibration/README.md) measured two disjoint reserved marker checks (each including a transversion requirement) across medieval segments from 8 to under 12 centimorgans (cM). Among testable medieval pairs with matched site/stratum/assay peers, 42.7% passed both checks on the original pair against 6.1% after substitution, yielding 110 clean segments across 80 pairs—including 48 pairs unlinked in the main 12 cM network (8 connecting Tàrrega and Erfurt).

This study tests whether admitting those 110 already-calibrated medieval 8–12 cM segments into a separate **expanded exploratory panel** (`outputs/exploratory_8cm.jsonl`, keeping the main 12 cM network unchanged) materially improves calibrated modern placement relative to matched reassignment within site, published population stratum, and direct assay.

## Competing Hypotheses

- **H1 (Calibrated placement improvement):** Adding the 110 calibrated 8–12 cM segments increases modern placement reach and/or dual-carrier same-locus concordance significantly above matched-reassignment expectations (`upper_tail <= 0.05` on paired per-draw incremental gains and total reach), with newly added dual-carrier quartets replicating single-copy diploid inheritance (`GP >= 0.99`) across all sites and transversions.
- **H0 (Geometric/hub-driven overlap null):** Additional modern single-hop extensions or dual-carrier hits produced by the 8–12 cM segments arise at rates comparable to shuffling complete starting-entry bundles within medieval site/stratum/assay blocks (`upper_tail > 0.05`), or fail diploid single-copy verification, leaving the 12 cM network and existing exploratory release preferable for placement.

## Frozen Public Inputs

1. Main portable panel (pinned pre-Norwich release): `genetic-networks/releases/da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f/jewish.jsonl` (`379` people, `1,566` frozen Behar/Bray starting entries across `619` of `1,916` public participants, `139` links across `70` pairs).
2. Prior exploratory panel (pinned pre-Norwich release): `genetic-networks/releases/da650205be64876c2617607b723ded141bec20ee7fe5d45eb8b24d343116dc5f/alternatives/jewish-exploratory.jsonl` (`144` links across `74` pairs, adding 5 calibrated cross-era 6–12 cM links from Study 10).
3. Study 11 calibrated segment inventory: `../11_calibration/outputs/{people,catalog,observations,blocks}.tsv`.
4. Toolkit: `genetic-network-discovery` (`python3 -B -m genetic_network` `placements`, `calibrate`, and `loci`).
5. Diploid verification inputs on compute host (read-only, zero downloads): archived Bray Ashkenazi array (`BB_bray467_96k.npz`), historical 2M matrix (`medieval_jewish_and_hist_2m.npz`), `AADR v66.p1` marker table (`v66.p1_2M_compatibility.aadr.patch.PUB.snp`), and archived `GLIMPSE2` `te32` HDF5s (`ch1..22.h5`).

## Admission Rule for the Expanded Exploratory Panel

Every added medieval segment must satisfy all pre-existing Study 11 criteria without altering any threshold:
- `series == "medieval"` and `minimum == "8"` (`8 <= length_cm < 12`),
- `coverage == "1"`, `hard == "0"`, `clean == "1"`, `include == "1"`,
- `replaced == "original"` with `check == "pass"` and `audit == "pass"` in `../11_calibration/outputs/observations.tsv`.

This uniquely selects all 110 segments (`80` pairs, `48` pairs unlinked in main, `8` Tàrrega–Erfurt pairs) and appends them to the 144 links of `jewish-exploratory.jsonl` (`254` total links across `118` pairs) under protocol `reserved-autosomal-ibd1-v1+retrospective-stage4-ibd1-6-to-12-v1+calibrated-medieval-ibd1-8-to-12-v1`.

## Pre-Registered Validation Gates and Calibration Protocol

All reassignment calibrations use the exact 10 site/stratum/assay blocks from `../11_calibration/outputs/blocks.tsv`, `DRAWS = 9,999`, and `SEED = 1348`.

- **Gate 1 (Exact Baseline Reproduction):** Running the toolkit and reassignment suite on `main` (`139` links) and `exploratory_base` (`144` links) must reproduce Study 11 monotone reach (`122` and `125` at `4 cM`, `main` `upper_tail = 0.2254`) and Study 14 undirected (`192`, `p = 0.0445`) and dual-carrier (`16` trios, `9` loci, `23` participants, `p = 0.0002`) results exactly.
- **Gate 2 (Monotone and Undirected Single-Hop Incremental Gain):** Evaluate monotone reach via `genetic_network placements` and `genetic_network calibrate` across `4, 5, 6, 7, 8, 10, 12 cM`, and undirected calendar-compatible reach (full panel and `I14903.AG` holdout) across `4, 6, 7, 8, 10, 12 cM`. Report paired per-draw incremental gains (`expanded - main` and `expanded - exploratory_base`) so chance overlap inflation is quantified directly.
- **Gate 3 (Dual-Carrier Same-Locus Concordance and Hub Sensitivity):** Evaluate all 11 scenarios from [Study 14](../../modern_placement/14_dual_carrier_placement/README.md) (`any_chrom_control`, `full_4cm`, `full_8cm`, `movable_4cm`, `movable_8cm`, and 6 leave-one-out hub holdouts) on `main` and `exploratory_8cm`, plus paired per-draw incremental gains (`expanded - main`) in trios, 10 cM loci, and participants.
- **Gate 4 (Diploid Single-Copy Audit on New Dual-Carrier Quartets):** Evaluate every newly added dual-carrier quartet on `GP >= 0.99` `GLIMPSE2` diploid genotypes and `BB_bray467_96k.npz` using Study 14's exact `diploid_check.py` (4-way `IBS0`, unbroken zero-conflict core, all-site and transversion `LLR_1v2` and `LLR_1vs`, and Bray zero-conflict specificity).

## Identifiability Limits

- Matched reassignment tests whether observed placement counts exceed network-geometry expectations given fixed medieval links and fixed modern entry bundles; it cannot assign individual descent probabilities or establish genealogical degree.
- The 110 added segments were originally discovered from `GLIMPSE2`/`ancIBD` calls and passed two disjoint reserved marker checks on the same ancient sample panel; they remain exploratory (`8–12 cM`) and do not modify the main `12 cM` release.
- Summed log-likelihood ratios in `diploid_check.py` compare 1-copy versus 2-copy and separate-copy models across linked sites without modeling linkage disequilibrium; they quantify relative model fit rather than calibrated posterior probabilities.
