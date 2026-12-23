# Pre-Registered Design: Direct Behar/Bray Modern Screen Against 1190 CE Norwich (`15_norwich_modern_screen`)

## 1. Objective and Scope

[Study 14](../14_norwich_network/README.md) promoted the two distinct, high-coverage `Pass`-release 1190 CE Norwich Chapelfield Jewish burials (`SB605.SG` and `SB676.SG`, `ENA:PRJEB55223`) into the public historical network ([`norwich_release`](../../network_registry/norwich_release/README.md): `164` main `12 cM` links; `318` exploratory `8 cM` links) using the frozen `1,566` modern starting entries originally screened on Erfurt and Tàrrega. Those frozen entries allowed living participants to step *into* Norwich only indirectly via an Erfurt or Tàrrega link.

This study completes the direct modern screen across all `1,916` registered public Behar (`1,449`, `A0000–A1448`) and Bray (`467`, `B0000–B0466`) participants on the exact `41,315` locked population-blind modern pair intervals from [`modern_placement/08_single_seed`](../../modern_placement/08_single_seed/README.md), answering four pre-registered questions:

1. **Direct modern-to-Norwich entry yield and damage audit:** How many qualifying modern entries (`priority == 1` and `balanced == 1`) match `SB605.SG` and `SB676.SG` under the exact locked `08_single_seed` screen using damage-masked un-imputed `norwich_2_clean_2m.npz` (primary) versus raw `AADR v66.p1` `2M` genotypes (damage audit)?
2. **Cohort specificity and `GP >= 0.99` 3-way diploid compatibility:** How do direct Norwich entries distribute across the `467` Bray Ashkenazi participants (`BB` and `AB`) versus the `1,449` Behar non-Ashkenazi / global negative-control cohort (`AA` and `AB`), and what fraction pass 3-way diploid single-copy evaluation (`mod_a x mod_b x Norwich`) on `ancibd_h5_38` `GP >= 0.99` markers?
3. **Placement, `9,999`-draw matched reassignment, and direct dual-carrier concordance:** When clean direct Norwich entries are appended to the live `norwich_release` panels (emitting candidate panels strictly inside `outputs/` while keeping released panels untouched), how many living participants connect to 1190 CE Norwich directly, indirectly via Erfurt/Tàrrega, or through both? Under `9,999`-draw matched reassignments (`genetic_network calibrate` on both Study 11's `10` blocks and an `11`-block set adding `[SB605.SG, SB676.SG]`, plus exact dual-carrier same-locus quartet reassignments), do direct Norwich entries co-localize with Norwich's `64` historical links to Erfurt, Tàrrega, and the other Norwich genome above chance?
4. **4-way diploid single-copy resolution:** On every `>= 4 cM` overlap uniting a direct Norwich entry with a Norwich-linked historical burial (within Norwich `SB605.SG x SB676.SG` or across Norwich x Erfurt/Tàrrega, including every direct dual-carrier quartet), what fraction exhibit `0` four-way `GP >= 0.99` conflicts (`c4 = 0`) and favor one shared chromosome copy (`LLR_1v2 > 0`, `LLR_1vs > 0`) on both all sites and transversions?

## 2. Established Tools and Locked Kernels

No new heuristic caller is introduced. Every component reuses locked project kernels or the official discovery toolkit:

- **Modern interval preparation and direct historical scoring:** Exact read-only reuse of [`modern_placement/04_backward`](../../modern_placement/04_backward/README.md) (`prepare.py`, `modern.py`, `history.py`, `direct.cpp`, `historical_screen.py`) and [`modern_placement/08_single_seed`](../../modern_placement/08_single_seed/README.md) (`measurements.py`, `seed.py`), verifying SHA-256 identity against `modern_lock.tsv` and `historical_lock.tsv`. `modern_placement/` remains strictly read-only.
- **Network placement, calibration, and loci:** Official `genetic-network-discovery` (`genetic_network placements`, `genetic_network calibrate --draws 9999 --seed 1348`, `genetic_network.loci --junctions 2`).
- **Diploid 3-way and 4-way compatibility and likelihoods:** Exact emission model ($\epsilon = 0.005$) from [`modern_placement/14_dual_carrier_placement/diploid_check.py`](../../modern_placement/14_dual_carrier_placement/diploid_check.py) evaluated on `ancibd_h5_38/ch1..22.h5` (`SB605.SG` `99.15%`, `SB676.SG` `99.35%` `GP >= 0.99`) across `AA.npz`, `AB.npz`, and `BB.npz`.
- **Dual-carrier same-locus reassignment:** Exact matched-block permutation framework (`9,999` draws, `seed = 1348`) from [`modern_placement/14_dual_carrier_placement/reassignment.py`](../../modern_placement/14_dual_carrier_placement/reassignment.py) and [Study 13](../13_exploratory_8cm_panel/README.md).

## 3. Pre-Registered Validation Gates

### Gate 1: Locked Kernel and Scoring Parity (Stage 1)

- Reconstructed `all.tsv` (`41,315` intervals), `previous.tsv`, `windows.tsv`, `both_arrays.npy`, `AA.npz`, `AB.npz`, `BB.npz`, `quality.tsv`, and `map.npz` must match `modern_placement/08_single_seed/outputs/modern_lock.tsv` and `historical_lock.tsv` byte-for-byte by SHA-256.
- Positive controls `I13863.AG.TW` and `ROQ4` scored through the same `direct.cpp` + `historical_screen.py` pipeline must reproduce `100%` of their qualifying entries in `modern_placement/08_single_seed/outputs/entries.tsv` (`0` missing, `0` extra, numeric `left_z`, `right_z`, and `gain` agreement within `1e-6`).
- Allele-polarity checks mapping `AA.npz`, `AB.npz`, and `BB.npz` onto `ancibd_h5_38/ch1..22.h5` via `AADR v66.p1` `2M` `.snp` alleles must pass `>= 99.0%` homozygote agreement on `I14903.AG` (`GP >= 0.99`), `>= 99.0%` homozygote agreement between `norwich_2_clean_2m.npz` and `ancibd_h5_38` on `SB605.SG` and `SB676.SG`, and allele-frequency correlation `r >= 0.85` on every chromosome.

### Gate 2: Released Baseline Parity (Stage 2)

- Baseline `norwich_release` panels ([`panel.jsonl`](../../network_registry/norwich_release/outputs/panels/panel.jsonl) `164` links; [`exploratory.jsonl`](../../network_registry/norwich_release/outputs/panels/exploratory.jsonl) `318` links, both with `1,566` frozen entries) must reproduce Study 14's exact `genetic_network placements` and `9,999`-draw monotone calibration participant counts (`135` at `4 cM` on `main_12cm`; `222` at `4 cM` on `exploratory_8cm`).

## 4. Candidate Panel Governance and Caveats

- Released panels in `network_registry/norwich_release/` and `genetic-networks/current/` remain unchanged; candidate augmented panels (`norwich_main_12cm_direct.jsonl`, `norwich_exploratory_8cm_direct.jsonl`) are emitted solely inside `outputs/` for inspection and review.
- Because `SB605.SG` and `SB676.SG` (`1150–1250 CE`, `mean_ce = 1200.0`) predate Erfurt (`1319.0 CE`) and Tàrrega (`1348.0 CE`), monotone backward chronology allows direct Norwich entries to step onward into the other Norwich burial (`1200.0 <= 1200.0`) or earlier burials, whereas Erfurt/Tàrrega entries step backward into Norwich. Both directional monotone reach and undirected/dual-carrier same-locus concordance between Norwich and Erfurt/Tàrrega are reported separately without conflation.
- As in Studies 13 and 14, summed diploid LLRs assume marker independence without modeling linkage disequilibrium, and shared medieval haplotypes indicate common ancestral segments rather than lineal descent from a specific burial.
