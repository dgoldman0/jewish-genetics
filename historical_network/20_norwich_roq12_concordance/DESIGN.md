# Study 20 — Official `genetic-network concordance` Calibration on Promoted Norwich + `ROQ12` Jewish Panels (`DESIGN.md`)

## 1. Objective & Scope

This study runs the read-only dual-carrier same-locus concordance engine (`genetic_network.concordance`, introduced in `genetic-network-discovery` commit `b3385a9`) on both promoted three-Norwich-root plus `ROQ12` Jewish panels exported by [norwich_release](../../network_registry/norwich_release/README.md):

1. **Primary `12 cM` panel (`panel.jsonl` / `jewish.jsonl`):** `383` historical profiles, `32` medieval roots (`22` Erfurt, `7` Tàrrega including un-imputed `ROQ12`, `3` 1190 CE Norwich `SB604.SG`/`SB605.SG`/`SB676.SG`), `197` measured links (`94` pairs), `1,916` modern participants, `1,918` protocol-matched modern starting entries (`1,566` Erfurt/Tàrrega + `352` direct Norwich).
2. **Exploratory `8 cM` panel (`exploratory.jsonl` / `alternatives/jewish-exploratory.jsonl`):** Identical roster and `1,918` starting entries with `367` measured links (`161` pairs).

Whereas [Study 18](../18_sb604_19panel_modern_snowball/README.md) evaluated quartet and participant totals with a study-local script at `4 cM` overlap, the toolkit's `genetic-network concordance` command adds standardized locus-level null calibration (`10 cM` bins), `--any-chrom-control` specificity checks, post-exclusion `--movable-only` filtering, multi-threshold sensitivity (`4, 6, 7, 8, 10, 12 cM`), and symmetric leave-one-out `--exclude` holdouts across the finalized `ROQ12`-inclusive panels.

## 2. Reassignment Block Designs

Two canonical `block`/`person` designs (`continuity.blocks_from()` format) accompany the calibration (`9,999` draws, `seed = 1348`, `bin_cm = 10`):

- **`blocks_11_perm_norwich3.tsv` (`11` blocks):** Retains the `10` site/stratum/assay Erfurt and Tàrrega blocks from [Study 11](../11_calibration/README.md) and places the three 1190 CE Norwich shotgun roots (`SB604.SG`, `SB605.SG`, `SB676.SG`) in one permutable block (`10`). Within-Norwich pairs permute among closely linked Norwich relatives, whereas cross-site Norwich × Erfurt and Norwich × Tàrrega quartets permute across the three Norwich profiles.
- **`blocks_10_fixed_norwich3.tsv` (`13` blocks):** Retains the `10` Erfurt/Tàrrega blocks and places each Norwich root in a fixed singleton block (`10`, `11`, `12`). Full calibration holds Norwich entries fixed while permuting Erfurt/Tàrrega; `--movable-only` isolates movable Erfurt/Tàrrega blocks exclusively.
- **`ROQ12` placement:** `ROQ12` carries `0` imputed segment links and `0` modern entries (`ROQ12 × ROQ2` enters the registry solely as a raw-BAM `screen_segment` family arm). Leaving `ROQ12` outside multi-person Tàrrega blocks avoids diluting Tàrrega null permutations with an unlinked profile.

## 3. Pre-Registered Scenarios, Controls & Parity Gates

For both `main` (`panel.jsonl`) and `exploratory` (`exploratory.jsonl`):

1. **Direct enumeration (`concordance()` at `4 cM`):** Full witness tables (`trios`), `10 cM` binned genomic loci (`loci`), and community-split tallies (`Erfurt`, `Norwich`, `Erfurt+Norwich`, `Erfurt+Tarrega`, `Norwich+Tarrega`, `Erfurt+Norwich+Tarrega`).
2. **Matched-block calibration (`calibrate_concordance()`):**
   - `b11_all` and `b11_mov` (`--movable-only`) across `any_chrom, 4, 6, 7, 8, 10, 12 cM`.
   - `b10_all` and `b10_mov` (`--movable-only`) across `any_chrom, 4, 6, 7, 8, 10, 12 cM`.
   - Symmetric holdouts on `B11` across `4, 8, 12 cM`: `--exclude SB604.SG SB605.SG SB676.SG` (all and `--movable-only`), `--exclude I14903.AG` (all and `--movable-only`), `--exclude SB604.SG`, `--exclude SB605.SG`, and `--exclude SB676.SG`.
3. **Parity gate against Study 18:** Exact four-decimal parity on observed counts, expected null means, and upper-tail $p$-values for all four overlapping `4 cM` scenarios (`b11_all` and `b10_all` on both panels) against [Study 18 `stage2_dual_carrier_calibration.tsv`](../18_sb604_19panel_modern_snowball/outputs/stage2_dual_carrier_calibration.tsv).
4. **Diploid single-copy cross-check:** Join every Norwich-involved concordant quartet against Study 18's `GP >= 0.99` 4-way diploid evaluation ([norwich3_direct_diploid_4way.tsv](../18_sb604_19panel_modern_snowball/outputs/norwich3_direct_diploid_4way.tsv)) to quantify how strongly dual-carrier interval concordance filters single-entry Norwich screening noise.

## 4. Identifiability Limits

Interval concordance identifies modern seeds overlapping both ends of a measured medieval segment at the same genomic locus; it leaves single-copy versus opposite-copy transmission to diploid genotype checks (such as Study 14 and Study 18's 4-way `LLR_1v2` / `LLR_1vs` audits). Left-endpoint `10 cM` locus binning (`floor(start_cm / 10)`) quantizes nearby intervals cleanly for permutation scoring without replacing coordinate-level interval clustering, and positive single-copy diploid support across `~20–28` generations in a bottlenecked founder population indicates medieval haplotype survival without resolving direct lineal descent from a specific buried individual.
