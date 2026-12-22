# East-Asian Allele-Frequency Inflation in Ancient-DNA IBD and the Medieval-to-Modern Ashkenazi Silk-Road Stratum (`08_silk_road_af_calibration`)

## Summary

Evaluating `272` unrelated public Gladstein–Hammer Ashkenazi Jewish genomes (`GH_272`), `100` matched 1000 Genomes European negative controls (`CEU` + `TSI`), and `50` medieval Jewish burials (`Erfurt`, `Norwich`, `Tàrrega`) across `588` non-overlapping `6 cM` autosomal windows (`134,042` LD-pruned SNPs; `23,474` transversions) quantifies an East-Asian local-ancestry stratum carried in living Ashkenazi Jews and already present in `14th`-century `Erfurt-EU` burials. On the identical SNP grid, `55.1%` (`150/272`) of `GH_272` participants carry at least one `6 cM` window with East-Asian versus European log-likelihood ratio `LLR_EAS_vs_EUR >= +10` nats (`mean = 0.783` windows per person) compared with `3.0%` (`3/100`, `mean = 0.030`) of `1000G CEU/TSI` controls (`Mann–Whitney p = 3.85 × 10⁻¹⁹`; transversions `>= +5` nats `p = 5.27 × 10⁻¹³`). Inside medieval Erfurt (`>= 300k` SNPs), `Erfurt-EU` (`n = 11`, `mean = 1.18` windows `>= +10`, `54.5%` carrying `>= 1`) exceeds `Erfurt-ME` (`n = 11`, `mean = 0.09`, `9.1%`; `p = 0.0115`). Scoring ancient-versus-modern or ancient-versus-ancient IBD under European allele frequencies (`af_EUR`) inside these East-Asian-shifted windows generates frequent false `>= 5.0 cM` IBD spikes (`LLR` up to `45.31`) against strict zero-kinship pre-contact **Americas** (`207 / 2,500 = 82.8 per 1,000 pairs`) and **East/SE Asia** (`211 / 2,500 = 84.4 per 1,000 pairs`) controls. Re-scoring under East-Asian allele frequencies (`af_EAS`, derived from `565` public `AADR v66.p1` modern East Asian genomes) collapses `93.2%` (`193/207`) of Americas hits, `98.1%` (`207/211`) of East/SE Asia hits, `96.6%` (`56/58`) of Mongolia Xiongnu hits, and `85.0%` (`68/80`) of Carpathian Avar hits below threshold (`LLR < 18`), with `0 / 250` genuine medieval-to-modern Jewish positive-control segments falling in `LLR_EAS_vs_EUR >= +10` windows.

![East-Asian local-ancestry distribution and af_EUR vs af_EAS IBD collapse](figures/silk_road_af_calibration.png)

## Key Findings

### 1. Unbiased East-Asian Local-Ancestry Enrichment (`Experiment A`)

Across all `588` non-overlapping `6 cM` windows (excluding `MHC` `chr6:25–35 Mb` and `inv_8p23.1` `chr8:7–13 Mb`; [group_enrichment.tsv](outputs/group_enrichment.tsv), [window_summary_modern.tsv](outputs/window_summary_modern.tsv), [window_summary_medieval.tsv](outputs/window_summary_medieval.tsv)):

| Cohort contrast | Metric | Group A mean (median; `> 0`) | Group B mean (median; `> 0`) | One-sided MWU `p` |
|---|---|---:|---:|---:|
| `GH_272 (272)` vs `1000G CEU/TSI (100)` | Windows `>= +10` nats (all SNPs) | `0.783` (`1.0`; `55.1%`) | `0.030` (`0.0`; `3.0%`) | `3.85 × 10⁻¹⁹` |
| `GH_272 (272)` vs `1000G CEU/TSI (100)` | Windows `>= +15` nats (all SNPs) | `0.375` (`0.0`; `32.0%`) | `0.010` (`0.0`; `1.0%`) | `2.73 × 10⁻¹⁰` |
| `GH_272 (272)` vs `1000G CEU/TSI (100)` | Max `6 cM` window LLR (all SNPs) | `+12.74` (`+11.01`) | `+0.41` (`-0.27`) | `3.86 × 10⁻³¹` |
| `GH_272 (272)` vs `1000G CEU/TSI (100)` | Windows `>= +5` nats (transversions) | `1.743` (`2.0`; `79.4%`) | `0.740` (`0.0`; `47.0%`) | `5.27 × 10⁻¹³` |
| `Erfurt_EU (11)` vs `Erfurt_ME (11)` (`>= 300k`) | Windows `>= +10` nats (full 461k LD) | `1.182` (`1.0`; `54.5%`) | `0.091` (`0.0`; `9.1%`) | `0.0115` |
| `Erfurt_EU (11)` vs `Erfurt_ME (11)` (`>= 300k`) | Max `6 cM` window LLR (full 461k LD) | `+13.86` (`+13.33`) | `+7.06` (`+7.24`) | `0.0128` |

Blind ranking of `6 cM` windows across `GH_272` ([top_eas_loci_gh272.tsv](outputs/top_eas_loci_gh272.tsv)) recovers `78` candidate Ashkenazi East-Asian local-ancestry intervals (up to `5/272` carriers `>= +10` and `LLR = +44.6`, with `0/100` `1000G` Europeans `>= +10` at all top 20 loci), several overlapping directly with `14th`-century `Erfurt-EU` burials (`chr4:95.6–102.7 Mb` in `I13866.AG` `+15.7`; `chr17:9.7–11.7 Mb` in `I14847.SG` `+8.7`; `chr11:71.0–78.3 Mb` in `I13862.AG` `+6.2`; `chr1:206.8–211.2 Mb` in `I13868.AG` `+14.5`).

### 2. Magnitude and Collapse of `af_EUR` IBD Inflation (`Experiment B`)

Scanning blindly selected top-`EAS` modern `GH_272` carriers (`n = 25`), median `GH_272` controls (`n = 10`), `1000G` European controls (`n = 15`), and top-coverage `Erfurt-EU` (`n = 10`) and `Erfurt-ME` (`n = 10`) burials against `300` stratified `AADR v66.p1` genomes (`100` Americas, `100` East/SE Asia, `70` Carpathian Avars, `30` Mongolia Xiongnu) using `ibd_hmm_2state.c` (`>= 5.0 cM`, `LLR >= 18.0`, `max_gap_mb < 3.0`, outside long-range LD; [af_inflation_summary.tsv](outputs/af_inflation_summary.tsv), [af_inflation_segments.tsv](outputs/af_inflation_segments.tsv)):

| Focal group | Ancient comparator stratum (`n_pairs`) | `af_EUR` hits `>= 18` (per 1k) | Inside `EAS >= +10` window | Collapsed `< 18` under `af_EAS` | Max `LLR_EUR` | Median `LLR` drop |
|---|---:|---:|---:|---:|---:|---:|
| `GH_Top25_EAS` | Americas zero-kinship (`2,500`) | `207` (`82.8/1k`) | `147` | `193 / 207` (`93.2%`) | `45.31` | `19.70` |
| `GH_Top25_EAS` | East/SE Asia zero-kinship (`2,500`) | `211` (`84.4/1k`) | `131` | `207 / 211` (`98.1%`) | `40.04` | `20.11` |
| `GH_Top25_EAS` | Carpathian Avars (`1,750`) | `80` (`45.7/1k`) | `48` | `68 / 80` (`85.0%`) | `35.65` | `20.18` |
| `GH_Top25_EAS` | Mongolia Xiongnu (`750`) | `58` (`77.3/1k`) | `38` | `56 / 58` (`96.6%`) | `38.29` | `20.21` |
| `EUR_Median10` | Americas zero-kinship (`1,000`) | `2` (`2.0/1k`) | `0` | `1 / 2` (`50.0%`) | `21.11` | `-0.20` |
| `Erfurt_EU_Top10` | Americas + East/SE Asia (`2,000`) | `21` (`10.5/1k`) | `14` | `20 / 21` (`95.2%`) | `24.13` | `19.3` |
| `Erfurt_EU_Top10` | Avars + Xiongnu (`1,000`) | `4` (`4.0/1k`) | `4` | `4 / 4` | `31.47` | `25.2` |
| `Erfurt_ME_Top10` | Americas + East/SE Asia + Xiongnu (`2,300`) | `0` | `0` | `—` | `0.00` | `—` |

Top individual examples include `GH_199 × I5319.SG` (`USA`, `chr15:37.1–48.1 Mb`, `LLR_EUR = 45.31 -> LLR_EAS = 13.35`, `EAS` window `+66.7`), `GH_199 × I34688.TW` (`Argentina`, `42.66 -> 0.0`), `GH_027 × BTO001.AG` (`Mongolia Xiongnu`, `chr2:150.1–168.6 Mb`, `38.29 -> 0.0`), and `GH_260 × KFJ011.AG` (`Hungary Avar`, `chr9:116.4–123.1 Mb`, `35.65 -> 0.0`).

### 3. Two-Sided Symmetry and Specificity on Genuine Medieval Jewish IBD (`Experiment C`)

Re-scoring European-ancestry tracts (such as `EUR_Median10 × European-admixed Avars`, `LLR_EAS_vs_EUR < 0`) blindly under `af_EAS` creates the symmetric reverse inflation (`LLR_EAS` up to `77.77`). Consequently, local-ancestry-aware IBD auditing requires **matching the frequency model to the interval's ancestry**—requiring `min(LLR_EUR, LLR_EAS)` whenever `LLR_EAS_vs_EUR >= +10` nats. On `250` genuine medieval Jewish (`Erfurt-ME` and `Norwich`) to `GH_272` positive-control IBD segments ([positive_control_segments.tsv](outputs/positive_control_segments.tsv)), `246 / 250` (`98.4%`) have negative `LLR_EAS_vs_EUR`, `249 / 250` (`99.6%`) sit below `+5`, and `0 / 250` exceed `+10` (`221 / 250` retain `LLR_AJ >= 14.0`).

## Interpretation Bounds

Elevated `LLR_EAS_vs_EUR` windows identify East-Asian-shifted local-ancestry segments shared by `GH_272` and medieval `Erfurt-EU` carriers and explain why uniform-`af_EUR` ancient-DNA IBD screens generate spurious cousin-scale peaks against Steppe, East Asian, and Native American genomes. These allele-frequency window tests do not date the exact century of East Asian admixture or uniquely assign a single medieval intermediary population (Silk Road, Khazar, Steppe, or Turkic/Mongolic) without direct multi-locus IBD replication under `af_EAS`.

## Verification and Provenance

- [DESIGN.md](DESIGN.md) · [outputs/inputs.tsv](outputs/inputs.tsv) · [outputs/ancient_roster.tsv](outputs/ancient_roster.tsv) · [outputs/group_enrichment.tsv](outputs/group_enrichment.tsv) · [outputs/top_eas_loci_gh272.tsv](outputs/top_eas_loci_gh272.tsv) · [outputs/af_inflation_summary.tsv](outputs/af_inflation_summary.tsv) · [outputs/af_inflation_segments.tsv](outputs/af_inflation_segments.tsv) · [outputs/positive_control_segments.tsv](outputs/positive_control_segments.tsv)

Run offline verification from the repository root:

```bash
python3 -B medieval_jewish_diaspora/08_silk_road_af_calibration/verify.py
```
