# Official `genetic-network concordance` Calibration on the Promoted Norwich + `ROQ12` Jewish Panels (`20_norwich_roq12_concordance`)

**Repository track:** `historical_network/20_norwich_roq12_concordance`  
**Pre-registered design:** [DESIGN.md](DESIGN.md)  
**Toolkit command:** `genetic-network concordance` (`genetic-network-discovery 0.8.2`, `genetic_network/concordance.py`)

## Summary of Findings

Running the toolkit's read-only dual-carrier same-locus concordance engine (`genetic_network.concordance`) across both promoted Norwich + `ROQ12` Jewish panels exported by [norwich_release](../../network_registry/norwich_release/README.md) (`panel.jsonl` / `jewish.jsonl` at `12 cM`, `197` links; `exploratory.jsonl` / `alternatives/jewish-exploratory.jsonl` at `8 cM`, `367` links; `1,918` protocol-matched modern entries across `1,916` participants) recovers strong same-locus enrichment across quartets, `10 cM` binned genomic loci, and living participants under `9,999` matched-block reassignments (`seed = 1348`). Promoting the three 1190 CE Norwich roots (`SB604.SG`, `SB605.SG`, `SB676.SG`) expands dual-carrier concordance from `16` quartets (`9` loci, `23` participants) to `27` quartets (`16` loci, `36` participants) on the main panel and from `35` quartets (`11` loci, `41` participants) to `90` quartets (`21` loci, `70` participants) on the exploratory panel. Adding `ROQ12` leaves concordance unchanged because `ROQ12` carries `0` imputed links and `0` modern starting entries (`ROQ12 × ROQ2` enters as a raw-BAM `screen_segment` family arm).

Requiring the same modern seed to match both ends of a measured medieval link at the same genomic interval strongly filters the single-entry Norwich screening noise documented in [Study 15](../15_norwich_modern_screen/README.md) and [Study 18](../18_sb604_19panel_modern_snowball/README.md), where `175 / 320` Bray `BB` and `0 / 32` Behar `AA` direct Norwich starts showed positive 3-way diploid `LLR_1vs`. Cross-checking all Norwich-involved concordant quartets against Study 18's `GP >= 0.99` 4-way diploid likelihoods ([norwich_diploid_crosscheck.tsv](outputs/norwich_diploid_crosscheck.tsv)) recovers positive `LLR_1v2` and `LLR_1vs` on `10 / 11` main quartets (`8 / 11` `strong_4way`, `11 / 11` with `0` transversion conflicts) and `53 / 55` exploratory quartets (`51 / 55` `strong_4way`, `54 / 55` with `0` transversion conflicts). The single main-panel diploid rejection (`S27920`, `SB604.SG × SB676.SG` on `chr12:90`, `9.87 cM`, `LLR_1v2 = -89.23`, `LLR_1vs = -23.57` despite `0 / 47` transversion conflicts) illustrates why diploid verification remains necessary downstream of interval concordance.

All four overlapping `4 cM` scenarios (`blocks_11` and `blocks_10` on both panels) reproduce Study 18's standalone quartet and participant expectations and upper-tail $p$-values identically to four decimal places ([study18_parity.tsv](outputs/study18_parity.tsv), `8 / 8` exact matches).

## Matched-Block Calibration, Specificity Controls & Holdouts

Selected scenarios from [sensitivity.tsv](outputs/sensitivity.tsv) (`9,999` draws, `seed = 1348`, `bin_cm = 10`; `B11` = [blocks_11_perm_norwich3.tsv](outputs/blocks_11_perm_norwich3.tsv), `B10` = [blocks_10_fixed_norwich3.tsv](outputs/blocks_10_fixed_norwich3.tsv)):

| Panel & Scenario | Min (cM) | Trios (Null Mean, $p$) | Loci (Null Mean, $p$) | Participants (Null Mean, $p$) |
|---|---:|---:|---:|---:|
| Main `B11` all (`any_chrom` ctrl) | `any_chrom` | `86` (`73.70`, `0.1399`) | `45` (`36.61`, `0.0046`) | `100` (`88.84`, `0.1040`) |
| Main `B11` all | `4` | `27` (`6.29`, `0.0001`) | `16` (`4.05`, `0.0001`) | `36` (`9.58`, `0.0001`) |
| Main `B11` all | `8` | `26` (`6.11`, `0.0001`) | `15` (`3.87`, `0.0001`) | `35` (`9.23`, `0.0001`) |
| Main `B11` `--movable-only` | `4` | `25` (`5.62`, `0.0001`) | `14` (`3.38`, `0.0001`) | `32` (`8.25`, `0.0001`) |
| Main `B10` all (Norwich fixed) | `4` | `27` (`11.28`, `0.0002`) | `16` (`7.70`, `0.0002`) | `36` (`16.89`, `0.0002`) |
| Main `--exclude` all 3 Norwich | `4` | `16` (`1.96`, `0.0002`) | `9` (`1.20`, `0.0002`) | `23` (`3.07`, `0.0002`) |
| Main `--exclude I14903.AG` | `4` | `12` (`4.26`, `0.0011`) | `10` (`3.26`, `0.0011`) | `21` (`7.36`, `0.0011`) |
| Exploratory `B11` all (`any_chrom` ctrl) | `any_chrom` | `145` (`102.73`, `0.0014`) | `51` (`45.21`, `0.0512`) | `128` (`109.70`, `0.0074`) |
| Exploratory `B11` all | `4` | `90` (`13.59`, `0.0001`) | `21` (`5.47`, `0.0002`) | `70` (`15.07`, `0.0001`) |
| Exploratory `B11` all | `8` | `71` (`11.58`, `0.0001`) | `19` (`5.12`, `0.0002`) | `67` (`13.77`, `0.0001`) |
| Exploratory `B11` `--movable-only` | `4` | `88` (`12.92`, `0.0001`) | `19` (`4.80`, `0.0002`) | `66` (`13.74`, `0.0001`) |
| Exploratory `B10` all (Norwich fixed) | `4` | `90` (`26.20`, `0.0001`) | `21` (`9.44`, `0.0001`) | `70` (`26.11`, `0.0001`) |
| Exploratory `--exclude` all 3 Norwich | `4` | `35` (`3.62`, `0.0001`) | `11` (`1.99`, `0.0001`) | `41` (`5.22`, `0.0001`) |
| Exploratory `--exclude I14903.AG` | `4` | `60` (`10.16`, `0.0001`) | `18` (`4.70`, `0.0001`) | `56` (`12.35`, `0.0001`) |
| Exploratory `--exclude SB676.SG` | `4` | `46` (`7.51`, `0.0001`) | `17` (`4.45`, `0.0001`) | `57` (`11.48`, `0.0001`) |

Unlocalized chromosome-wide link pairing (`any_chrom`) shows small enrichment (`1.17×` main quartets, $p = 0.1399$; `1.41×` exploratory quartets, $p = 0.0512$ on loci), rising to `4.29×` main and `6.62×` exploratory quartets once `>= 4 cM` same-locus overlap is required. Holding out the dominant Erfurt hub `I14903.AG` or any single Norwich burial (`SB604.SG`, `SB605.SG`, `SB676.SG`) preserves elevated enrichment across both panels (`p = 0.0001–0.0011` at `4 cM`, `p = 0.0001–0.0072` under `--movable-only`).

## Community Breakdown of Concordant Loci

From [locus_community_summary.tsv](outputs/locus_community_summary.tsv) and [loci.tsv](outputs/loci.tsv):

| Panel | Community Split | Loci | Trios | `10 cM` Locus Bins |
|---|---|---:|---:|---|
| Main (`16` loci, `27` trios) | `Erfurt` | `8` | `15` | `chr2:130, chr4:20, chr5:130, chr6:60, chr6:110, chr8:120, chr10:130, chr22:30` |
| Main | `Norwich` | `4` | `5` | `chr4:40, chr4:50, chr10:110, chr12:90` |
| Main | `Erfurt+Norwich` | `3` | `6` | `chr1:30, chr3:100, chr5:60` |
| Main | `Erfurt+Tarrega` | `1` | `1` | `chr1:90` |
| Exploratory (`21` loci, `90` trios) | `Erfurt` | `9` | `23` | `chr1:80, chr2:130, chr5:130, chr5:140, chr6:60, chr6:110, chr8:120, chr10:130, chr22:30` |
| Exploratory | `Norwich` | `4` | `5` | `chr4:40, chr4:50, chr10:110, chr12:90` |
| Exploratory | `Erfurt+Norwich` | `5` | `16` | `chr1:30, chr3:100, chr5:60, chr12:120, chr16:90` |
| Exploratory | `Erfurt+Tarrega` | `1` | `1` | `chr1:90` |
| Exploratory | `Norwich+Tarrega` | `1` | `1` | `chr9:80` |
| Exploratory | `Erfurt+Norwich+Tarrega` | `1` | `44` | `chr4:20` |

Both panels contain `0` Tàrrega-only concordant loci. In the exploratory panel, `chr4:20` upgrades from an Erfurt-only main locus to a three-community hotspot uniting `SB676.SG`, `ROQ2`, `I14903.AG`, and `I14741.AG.TW` across `44` quartets and `20` modern participants, accounting for nearly half of all exploratory quartets.

## Reproduction and Verification

```sh
cd historical_network/20_norwich_roq12_concordance
python3 -B run.py --tool ../../../genetic-network-discovery
python3 -B verify.py --tool ../../../genetic-network-discovery
```

Tracked files: [run.py](run.py), [verify.py](verify.py), [outputs/inputs.tsv](outputs/inputs.tsv), [outputs/blocks_11_perm_norwich3.tsv](outputs/blocks_11_perm_norwich3.tsv), [outputs/blocks_10_fixed_norwich3.tsv](outputs/blocks_10_fixed_norwich3.tsv), [outputs/sensitivity.tsv](outputs/sensitivity.tsv), [outputs/loci.tsv](outputs/loci.tsv), [outputs/locus_community_summary.tsv](outputs/locus_community_summary.tsv), [outputs/trios_main.tsv](outputs/trios_main.tsv), [outputs/trios_exploratory.tsv](outputs/trios_exploratory.tsv), [outputs/norwich_diploid_crosscheck.tsv](outputs/norwich_diploid_crosscheck.tsv), and [outputs/study18_parity.tsv](outputs/study18_parity.tsv).
