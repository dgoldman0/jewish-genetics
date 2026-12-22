# Unbiased Ancient Mediterranean to Living Jewish Diaspora Sweep and Behar/Tartu Reference Audit (`mediterranean_diaspora_sweep`)

## Summary

This study conducts three strictly public genome-wide audits across `681` historical Mediterranean `AADR v66.p1` burials (`800 BCE–1850 CE`, `>= 300k` SNPs), `50` published medieval Jewish burials (`Erfurt`, `Norwich`, `Tàrrega`), `272` unrelated Gladstein–Hammer Ashkenazi controls (`GH_272`), `100` matched 1000 Genomes European controls (`CEU` + `TSI`), and `1,774` Behar/Tartu (`khazar3`) global and diaspora genomes:

1. **Blind 681-Mediterranean sweep (`Pillar 1`, `271,932` ancient–modern pairs):** Across all `50` medieval Jewish benchmarks, the unphased 2-state IBD HMM recovers `2,434` clean `>= 5.0 cM` (`LLR >= 20`) segments in `GH_272` (`179.0` per `1,000` pairs) against `0` in `1000G CEU/TSI` (`0 / 5,000` pairs), with high-coverage burials reaching `92–152` unique `GH_272` carriers and `14–29` multi-carrier loci. Across all `681` non-Jewish / unlabeled historical Mediterranean burials (`331` Italy, `151` Iberia, `42` North Africa, `43` Levant/Egypt, `114` Anatolia/Aegean), **`0 / 681` match this multi-carrier medieval Jewish profile** (weighing strongly against any cryptic medieval Jewish burial hiding in the clean Mediterranean `AADR` corpus). At the aggregate regional level, `GH_272` shows elevated `>= 5 cM` sharing with ancient **Anatolia & Aegean** burials (`45 / 31,008 = 1.451/1k` vs `2 / 11,400 = 0.175/1k` in `1000G CEU/TSI`, `8.3×`, Fisher `p = 6.64 × 10⁻⁵`), contrasting with matched rates in Italy (`0.755` vs `0.665/1k`) and Iberia (`1.096` vs `1.060/1k`).
2. **`Behar/Tartu` empirical Ashkenazi-IBD metadata hygiene audit (`Pillar 2`, `482,528` diploid pairs + `74,433` `GRC` classification pairs):** Direct diploid Cotterman IBD1 scanning (`>= 4.0 cM`, `LLR >= 16.0`) isolates the `6`-sample `FranceJewF` cohort (`28.6–34.7 cM/AJ`, median `32.4 cM/AJ`, matching `Ashkenazy_Jews` `11.1–31.6 cM/AJ` against `0.125 cM/AJ` mean in `125` out-of-region controls), flags high-sharing reference outliers (`TunisiaJew6074` at `22.63 cM/AJ`, `HGDP00520` `4.10`, `HGDP00521` `3.10`, `Croatia_Cro198` `2.16`, plus `SyriaJewK6` at `9.26 cM/AJ`), and decodes all **`43` unlabeled `GRC12118082–129` Estonian Biocentre plate IDs** directly by diploid IBD (spanning Ashkenazi `GRC12118117` sharing `665.7 cM` with `FranceJewF59` and `GRC12118085` at `26.5 cM/AJ`, Druze `GRC12118105` sharing `6,204.5 cM` summed across Druze, plus Sephardic, Moroccan, Samaritan, Iraqi, Iranian, Kurdish, Yemenite, Caucasian, Bukharan, Ethiopian, Cochin, and Bene Israel Jewish individuals).
3. **Pan-diaspora medieval-to-living bridges (`Pillar 3`, `94,022` pairs):** Across `~110` outlier-cleaned `Behar/Tartu` populations, the top four populations ranked blindly by transversion- and `IBS0`-verified `>= 5 cM` sharing with the `50` medieval Jewish burials are `FranceJewF` (`20.0/1k`), `Ashkenazy_Jews` (`16.2/1k`), `ItalyJew` (`14.0/1k`), and `Sephardic_Jews` (`5.26/1k`), against `1 / 6,250` (`0.16/1k`) across `125` strict out-of-region controls (`Han`, `Japanese`, `Yoruba`, `BiakaPygmy`, `Mandenka`)—where that lone `Han` hit (`I14738.SG × HGDP00786`, `chr11:36.5–45.9 Mb`) lands directly on the `chr11` East-Asian local-ancestry window identified independently in [08_silk_road_af_calibration](../medieval_jewish_diaspora/08_silk_road_af_calibration/README.md).

![Blind 681-Mediterranean sweep and Behar/Tartu empirical Ashkenazi-IBD audit](figures/mediterranean_diaspora_sweep.png)

## Key Findings

### 1. Blind Mediterranean Sweep and Resolution Bound (`Pillar 1`)

Regional summary across all `681` clean historical Mediterranean burials (`-800` to `1850 CE`, `>= 300k` SNPs) and `50` medieval Jewish benchmarks on the `134,042`-SNP LD-pruned array overlap ([pillar1_region_summary.tsv](outputs/pillar1_region_summary.tsv), [pillar1_med_loci.tsv](outputs/pillar1_med_loci.tsv), [pillar1_medieval_benchmark.tsv](outputs/pillar1_medieval_benchmark.tsv)):

| Cohort / Mediterranean region | Burials | `GH_272` hits `>= 20` (per 1k) | `1000G EUR` hits `>= 20` (per 1k) | Aggregate Fisher `p` | Multi-carrier loci (`>= 3` GH) | Verified enriched loci |
|---|---:|---:|---:|---:|---:|---:|
| **Medieval Jewish benchmark (`Erfurt/Norwich/Tàrrega`)** | `50` | `2,434` (`179.0`) | `0` (`0.00`) | `< 10⁻³⁰⁰` | `327` | *(positive benchmark)* |
| **Anatolia & Aegean** (`Turkey, Greece`) | `114` | `45` (`1.451`) | `2` (`0.175`) | `6.64 × 10⁻⁵` | `1` (`BOG020.SG`, subthreshold) | `0` |
| **North Africa** (`Tunisia, Algeria`) | `42` | `25` (`2.188`) | `5` (`1.190`) | `0.144` | `1` (`I24206.AG`, subthreshold) | `0` |
| **Levant & Egypt** (`Lebanon, Israel, Syria, Egypt`) | `43` | `11` (`0.940`) | `1` (`0.233`) | `0.126` | `0` | `0` |
| **Iberia** (`Spain, Portugal`) | `151` | `45` (`1.096`) | `16` (`1.060`) | `0.521` | `0` | `0` |
| **Italy** (`331` Roman–Medieval burials) | `331` | `68` (`0.755`) | `22` (`0.665`) | `0.349` | `1` (`R1221.SG`, subthreshold) | `0` |

None of the three raw `>= 3`-carrier Mediterranean clusters (`BOG020.SG` `chr1`, `R1221.SG` `chr6`, `I24206.AG` `chr13`) reaches single-copy diploid carrier-vs-carrier compatibility (`med_pair_ibs0 = 0.010–0.030`) or Fisher enrichment (`p >= 0.28`). Direct inspection of Imperial Rome `R80.SG` (`27–206 calCE`, `chr2:23.2–29.5 Mb`, which carries only `460` unpruned SNPs and `56` transversions on the `232k` array grid) returns `1 / 272` unphased `GH_272` matches (`GH_090`, `5.11 cM`, `LLR = 13.29`), quantifying the lower resolution bound of unphased pseudo-haploid `134k` array scans: high recall for medieval bottleneck-era segments (`>= 8–10 cM`), attenuation near `5 cM` Roman-era intervals where diploid imputation or phased WGS retains power.

### 2. `Behar/Tartu` (`khazar3`) Metadata Hygiene Audit (`Pillar 2`)

Across `482,528` diploid-diploid pairs (`1,774` `Behar/Tartu` × `272` `GH_272` on `62,100` LD-pruned shared SNPs, `>= 4.0 cM`, `LLR >= 16.0`; [behar_aj_ibd_audit.tsv](outputs/behar_aj_ibd_audit.tsv), [behar_flagged_outliers.tsv](outputs/behar_flagged_outliers.tsv), [behar_grc_classification.tsv](outputs/behar_grc_classification.tsv)):

- **Reference calibration:** `Ashkenazy_Jews` (`n = 21`) average `24.0 cM/AJ` (range `11.1–31.6`), `FranceJewF` (`n = 6`) average `32.4 cM/AJ` (`28.6–34.7`, matching western Ashkenazi controls), and `125` out-of-region controls (`Han, Japanese, Yoruba, BiakaPygmy, Mandenka`) average `0.125 cM/AJ` (`max = 0.335`).
- **Flagged reference outliers:** `TunisiaJew6074` (`22.63 cM/AJ`, `263/272` GH pairs), `SyriaJewK6` (`9.26 cM/AJ`), `HGDP00520` (`French`, `4.10 cM/AJ`, `121/272`), `HGDP00521` (`French_discover`, `3.10 cM/AJ`, `99/272`), and `Croatia_Cro198` (`2.16 cM/AJ`, `73/272`), followed just below the `2.0 cM` threshold at `LLR >= 16` by `belorus1`, `hungary6`, `UkrainePol19`, `Ukraine136`, and `Pole_Poland3`.
- **Direct diploid-IBD classification of all `43` unlabeled `GRC12118082–129` plate IDs:** Pairwise diploid IBD against all `1,731` labeled `Behar/Tartu` samples resolves the plate batch into `2` Ashkenazi (`GRC12118117` `32.7 cM/AJ` sharing `665.7 cM` with `FranceJewF59`; `GRC12118085` `26.5 cM/AJ`), `4` Druze (`GRC12118105` `6,204.5 cM` summed across Druze, `GRC12118093`, `GRC12118099`, `GRC12118120`), `2` Sephardic, `3` Moroccan Jewish, `1` Samaritan (`GRC12118097`), `3` Yemenite Jewish, `2` Iraqi Jewish, `2` Kurdish Jewish, `2` Iranian Jewish, `3` Georgian Jewish, `2` Azerbaijani Jewish, `4` Bukharan/Uzbekistan Jewish, `2` Ethiopian Jewish, `3` Cochin Jewish, `2` Bene Israel Jewish, and `6` non-Jewish Eurasian/South Asian/African samples—showing why unscreened `GRC` rows must remain segregated from regional controls.

### 3. Pan-Diaspora Medieval-to-Living Haplotype Bridges (`Pillar 3`)

After excluding flagged outliers and `GRC` rows, scanning the `50` medieval Jewish burials against `Behar/Tartu` (`>= 5.0 cM`, `LLR >= 18.0`, `TV_LLR >= 3.0`, pseudo-haploid `IBS0 <= 0.17`; [pillar3_branch_summary.tsv](outputs/pillar3_branch_summary.tsv), [pillar3_diaspora_bridges.tsv](outputs/pillar3_diaspora_bridges.tsv)) ranks `FranceJewF` (`20.0/1k`), `Ashkenazy_Jews` (`16.2/1k`), `ItalyJew` (`14.0/1k`), and `Sephardic_Jews` (`5.26/1k`) first among all `~110` public populations. Notable transversion-verified non-Ashkenazi bridges include:

| Medieval burial | Modern diaspora partner (`cM/AJ`) | Locus (GRCh37) | Length (`cM`) | `LLR_EUR` | `TV_LLR` | Raw `IBS0` |
|---|---|---|---:|---:|---:|---:|
| `I14852.AG.TW` (`Erfurt-ME`) | `ItalyJew3` (`11.3`) | `chr20:2.3–17.7 Mb` | `33.22` | `28.98` | `+4.91` | `0.109` |
| `SB604.SG` (`Norwich 1190`) | `sephardic9tur` (`4.1`) | `chr15:49.4–59.1 Mb` | `9.39` | `26.95` | `+5.88` | `0.026` |
| `I14738.SG` (`Erfurt-EU`) | `ItalyJew10` (`16.5`) | `chr13:48.0–58.3 Mb` | `6.26` | `22.50` | `+3.08` | `0.151` |
| `ROQ4` (`Tàrrega 1348`) | `ItalyJew3` (`11.3`) & `ItalyJew1` (`9.7`) | `chr11:84.4–107.6 Mb` | `20.27` / `9.11` | `22.12` / `19.42` | `+3.70` / `+7.03` | `0.127` / `0.093` |
| `ROQ4` (`Tàrrega 1348`) | `sephardic12bul` (`11.5`) | `chr6:97.4–108.9 Mb` | `11.75` | `21.46` | `+3.46` | `0.134` |
| `SB604.SG` (`Norwich 1190`) | `sephardic17bul` (`7.4`) | `chr6:34.9–40.9 Mb` | `7.24` | `21.28` | `+4.53` | `0.119` |
| `I14738.SG` (`Erfurt-EU`) | `iraq_jew9` (`0.42`) | `chr1:62.1–70.9 Mb` | `11.05` | `20.91` | `+6.59` | `0.116` |
| `SB605.SG` (`Norwich 1190`) | `ItalyJew5` (`2.4`) | `chr6:16.2–22.1 Mb` | `8.66` | `19.09` | `+3.37` | `0.090` |

## Interpretation Bounds

Pillar 1 bounds both presence and detectability: unphased `134k` array scans detect medieval Jewish community burials at `~100×` background rates (`0 / 681` cryptic matches across historical Mediterranean `AADR`) while attenuating on `~5 cM` Roman-era pseudo-haploid tracts where diploid imputation or phased WGS is required. Individual medieval-to-diaspora bridges in Pillar 3 document shared ancestral intervals across Italian, Sephardic, and Iraqi Jewish participants while leaving exact divergence dates and geographic routes open.

## Verification and Provenance

- [DESIGN.md](DESIGN.md) · [outputs/inputs.tsv](outputs/inputs.tsv) · [outputs/mediterranean_roster.tsv](outputs/mediterranean_roster.tsv) · [outputs/pillar1_region_summary.tsv](outputs/pillar1_region_summary.tsv) · [outputs/pillar1_med_loci.tsv](outputs/pillar1_med_loci.tsv) · [outputs/pillar1_medieval_benchmark.tsv](outputs/pillar1_medieval_benchmark.tsv) · [outputs/behar_aj_ibd_audit.tsv](outputs/behar_aj_ibd_audit.tsv) · [outputs/behar_flagged_outliers.tsv](outputs/behar_flagged_outliers.tsv) · [outputs/behar_grc_classification.tsv](outputs/behar_grc_classification.tsv) · [outputs/pillar3_branch_summary.tsv](outputs/pillar3_branch_summary.tsv) · [outputs/pillar3_diaspora_bridges.tsv](outputs/pillar3_diaspora_bridges.tsv)

Run offline verification from the repository root:

```bash
python3 -B mediterranean_diaspora_sweep/verify.py
```
