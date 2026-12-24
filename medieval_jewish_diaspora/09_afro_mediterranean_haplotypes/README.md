# Genome-Wide Afro-Mediterranean Founder Haplotypes and `chr3p21.31` Recombination-Desert Persistence (`09_afro_mediterranean_haplotypes`)

## Summary

Across `5,019` autosomal SNPs (`968` transversions) where an allele sits at `>= 15%` in Sub-Saharan African references and `<= 1%` in European non-Jewish references (`>= 20×` ratio; excluding `MHC` and `8p23.1`), `272` public Ashkenazi Jewish genomes (`GH_272`) carry `3.49×` the mean African-enriched allele rate of `100` matched `1000 Genomes` European controls (`1.032%` vs `0.296%`; `CEU = 0.207%`, `TSI = 0.366%`; one-sided Mann–Whitney `p = 2.49 × 10⁻⁴⁹`, transversions `p = 2.68 × 10⁻⁴⁹`, `2.82×` above Tuscans `p = 6.52 × 10⁻³²`). A blind `4-Mb` autosomal screen identifies `207` distinct multi-SNP Afro-Mediterranean pockets in `GH_272` (`>= 4` hits per person), including founder-amplified intervals carried by `4%–10%` of living Ashkenazi participants (`chr10:30–34 Mb` `27/272`, `chr2:160–164 Mb` `26/272`, `chr21:16–20 Mb` `22/272`, `chr14:30–34 Mb` `15/272`, `chr22:42–46 Mb` `12/272`). Contrasting that genome-wide pattern with deep locus dissection of the `chr3p21.31` (`GRCh37 chr3:44.0–53.0 Mb`) recombination desert highlights an opposing persistence mode: low recombination preserves multi-megabase physical tracts across millennia, yet the intact `46–52 Mb` Afro-Mediterranean core haplotype remained rare across living Ashkenazi cohorts (`0/272` in `GH_272`, one-sided 95% upper bound `1.10%`; `0/467` in `Bray`, upper bound `0.64%`, assayed via ascertainment-immune `IBS0` against the naturally homozygous `9+ Mb` Sardinian run-of-homozygosity anchor `HGDP00672.DG`). Global ancient and phased medieval screening across `23,098` `AADR v66.p1` genomes, `243` `Carrión et al. Cell 2026` Iberian burials, `6,088` historical people in the `19`-panel `genetic-networks` release (`ef9e070`), and `35` phased diploid medieval Jewish burials places `4035–3804 calBCE` Late Neolithic Tunisia (`I22852.AG`) as the earliest non-Sub-Saharan ancient carrier of the derived `46–51 Mb` core (`0.00` allele fraction in Altai Neanderthal, Vindija Neanderthal, Tianyuan, Ust-Ishim, and Taforalt) and identifies a recombined right-half segment (`49–52 Mb`) in `1348 CE` Tàrrega Catalan Jew `ROQ13` (`169/169 = 100.0%` phased identity to `HGDP00672.DG` on `49–50 Mb`; `96.7%` to `I22852.AG` on `50–51 Mb`; `11/13` clade alleles on `51–52 Mb`).

![Genome-wide Afro-Mediterranean founder pockets, chr3p21.31 IBS0 diaspora ceiling, and 1-Mb archaic polarity](figures/afro_med_haplotypes.png)

## Validation Gates

All four quality-control and reference-concordance gates pass with dual-trial byte-identical outputs (`trial_a` vs `trial_b`; [validation_gates.tsv](outputs/validation_gates.tsv), [exp_d_hgdp_controls.tsv](outputs/exp_d_hgdp_controls.tsv)):

| Gate | Status | Observed Result |
|---|---|---|
| `Gate1a_khazar3_AADR_polarity` | `PASS` | `243` unambiguous aligned SNPs in `chr3:44–53 Mb`; `r(khazar3, GH_272) = 0.98121`, `max_abs_diff = 0.1597`, `r(khazar3, AADR_WE) = 0.97981` (zero strand flips) |
| `Gate1b_HGDP_public_anchors` | `PASS` | `4/4` Mediterranean/Levantine carriers recovered: `HGDP00672.DG` homozygous (`68/68`, `draw = 1.0000`, `Z = 89.15`); `HGDP00635.DG` (`48/68`, `Z = 57.24`), `HGDP00568.DG` (`48/68`, `Z = 30.46`), `HGDP00561.DG` (`48/67`, `Z = 44.26`) |
| `Gate1c_khazar3_HGDP00672_IBS0_selfctrl` | `PASS` | `HGDP00672` self-recovers inside `Behar/khazar3` with `0/120` opposing homozygotes across `46–52 Mb` (`0/431` heterozygotes across `44–53 Mb` vs `37.1%` heterozygosity on the rest of `chr3`) |
| `Gate2_ExpA_GH272_vs_1000G_enrichment` | `PASS` | `GH_272` vs `1000G EUR` Mann–Whitney `p_all = 2.49 × 10⁻⁴⁹`, `p_tv = 2.68 × 10⁻⁴⁹`, `p_vs_TSI = 6.52 × 10⁻³²` |

## Key Findings

### 1. Hypothesis-Free Genome-Wide Afro-Mediterranean Screen (`Experiment A`)

Evaluating `GH_272` (`272` Ashkenazi) against `1000G` `CEU` (`44`) and `TSI` (`56`) across all `22` autosomes ([exp_a_genome_enrichment.tsv](outputs/exp_a_genome_enrichment.tsv), [exp_a_top_loci_22chr.tsv](outputs/exp_a_top_loci_22chr.tsv)) recovers widespread elevation of African-enriched, European-rare haplotypes across the Ashkenazi genome, replicating identically on transversions:

| Metric | `GH_272` (`n = 272`) | `1000G EUR` (`n = 100`) | `1000G CEU` (`n = 44`) | `1000G TSI` (`n = 56`) | One-sided MWU `p` |
|---|---:|---:|---:|---:|---:|
| Mean allele rate (`5,019` all SNPs) | `0.010322` | `0.002963` | `0.002072` | `0.003663` | `2.49 × 10⁻⁴⁹` |
| Mean allele rate (`968` transversions) | `0.010316` | `0.002909` | `0.002113` | `0.003534` | `2.68 × 10⁻⁴⁹` |
| `GH_272` vs `1000G TSI` (all SNPs) | `0.010322` | — | — | `0.003663` | `6.52 × 10⁻³²` |
| Distinct `4-Mb` pockets (`>= 4` hits) | `207` | `36` | — | — | — |
| `chr3:44–53 Mb` array subset (`n = 10` SNPs) | `0.009198` (`max = 3`) | `0.005000` (`max = 3`) | — | — | — |

The highest-frequency blind Ashkenazi Afro-Mediterranean pockets (`>= 4` hits per person) reach `4%–10%` carrier rates with near-zero carriage in `1000G` Europeans:

| Locus (`GRCh37`) | Genetic span (`cM`) | `n` AFR SNPs (`TV`) | `GH_272` `>= 4` (`>= 6`) | `1000G EUR` `>= 4` | `GH_272` mean AF | `1000G` mean AF |
|---|---:|---:|---:|---:|---:|---:|
| `chr10:30–34 Mb` | `2.97` | `19` (`2`) | `27/272` (`21`) | `2/100` | `0.02677` | `0.00526` |
| `chr2:160–164 Mb` | `1.36` | `13` (`1`) | `26/272` (`21`) | `0/100` | `0.02786` | `0.00385` |
| `chr21:16–20 Mb` | `10.63` | `42` (`11`) | `22/272` (`11`) | `0/100` | `0.01402` | `0.00119` |
| `chr14:30–34 Mb` | `5.54` | `19` (`2`) | `15/272` (`1`) | `0/100` | `0.01530` | `0.00184` |
| `chr8:32–36 Mb` | `1.20` | `13` (`3`) | `15/272` (`15`) | `3/100` | `0.01642` | `0.00847` |
| `chr22:42–46 Mb` | `7.42` | `15` (`1`) | `12/272` (`9`) | `0/100` | `0.01631` | `0.00400` |
| `chr1:170–174 Mb` | `2.64` | `21` (`3`) | `11/272` (`5`) | `1/100` | `0.00850` | `0.00357` |
| `chr17:48–52 Mb` | `3.77` | `9` (`2`) | `10/272` (`1`) | `0/100` | `0.02107` | `0.00000` |

### 2. Array-Complete `chr3p21.31` Diaspora Carrier Bounds (`Experiment B`)

Commercial genotyping arrays under-ascertain ultra-rare (`p_WE <= 0.02`) variants inside `chr3:44–53 Mb` (`10` sites on `GH_272`, `0` on `Bray_467`, `2` on `Behar/khazar3`). Public Sardinian whole-genome carrier `HGDP00672.DG` sits inside a `9+ Mb` run of homozygosity spanning the entire `chr3:44–53 Mb` locus (`0/431` heterozygotes on the independent `Behar/khazar3` Illumina array vs `37.1%` heterozygosity across the rest of `chr3`), enabling an ascertainment-immune opposing-homozygote (`IBS0`) screen across all `2,613` public modern individuals ([exp_b_diaspora_ibs0_summary.tsv](outputs/exp_b_diaspora_ibs0_summary.tsv), [exp_b_top_ibs0_individuals.tsv](outputs/exp_b_top_ibs0_individuals.tsv), [exp_b_chr3_afrenrich_gh272_vs_eur.tsv](outputs/exp_b_chr3_afrenrich_gh272_vs_eur.tsv)):

| Cohort / Population | `n` | Typed `46–52 Mb` sites | Intact `46–52 Mb` (`OH <= 1.5%`) | One-sided 95% upper bound | Min `OH` (`46–52 Mb`) | Zero `OH` in `47–49.3 Mb` |
|---|---:|---:|---:|---:|---:|---:|
| `Behar` Sardinian (pos. self-control) | `27` | `120` | `1` (`HGDP00672`) | `16.40%` | `0/120` (`0.00%`) | `1/27` (`30` sites) |
| `Bray_467` Ashkenazi | `467` | `83` | `0` | `0.64%` | `7/83` (`8.43%`) | `24/467` (`18` sites) |
| `GH_272` Ashkenazi | `272` | `221` | `0` | `1.10%` | `21/221` (`9.50%`) | `0/272` (`66` sites; min `3/66`) |
| `Behar` Ashkenazi (`Ashkenazy_Jews`) | `21` | `120` | `0` | `13.29%` | `15/120` (`12.50%`) | `0/21` (`30` sites) |
| `Behar` Tunisian Jews (`TunisiaJew`) | `6` | `120` | `0` | `39.30%` | `11/120` (`9.17%`) | `1/6` (`TunisiaJew1544`) |
| `Behar` Italian Jews (`ItalyJew`) | `10` | `120` | `0` | `25.89%` | `12/120` (`10.00%`) | `1/10` (`ItalyJew5`) |
| `Behar` Libyan Jews (`LibyaJew`) | `6` | `120` | `0` | `39.30%` | `18/120` (`15.00%`) | `1/6` (`LibyaJew1579`) |
| `Behar` Iraqi Jews (`Iraq_Jews`) | `10` | `120` | `0` | `25.89%` | `17/120` (`14.17%`) | `1/10` (`iraq_jew9`) |
| `Behar` Druze (`HGDP00568` het carrier) | `42` | `120` | `0` | `6.88%` | `7/120` (`5.83%`) | `0/42` (min `2/30`) |
| `1000G` Tuscan (`TSI`) | `56` | `221` | `0` | `5.21%` | `24/221` (`10.86%`) | `0/56` (`66` sites; min `4/66`) |
| `1000G` European (`CEU`) | `44` | `221` | `0` | `6.58%` | `27/221` (`12.22%`) | `0/44` (`66` sites; min `7/66`) |

Zero intact `46–52 Mb` carriers appear in `GH_272` (`0/272`, upper bound `1.10%`) or `Bray_467` (`0/467`, upper bound `0.64%`), indicating that the intact `6 Mb` Mediterranean core haplotype escaped heavy Ashkenazi founder amplification compared with the `4%–10%` pockets in Experiment A. On the broader array-typed `p_WE <= 0.05` African-enriched panel across `chr3:44–53 Mb` (`27` SNPs), `GH_272` retains a modest excess over `1000G` Europeans (`0.01970` vs `0.01593`, one-sided Mann–Whitney `p = 0.0199`; `15/272` with `>= 4` hits, led by `GH_067` `7/27` and `GH_095` `6/26`), with carrier-pair `IBS0` (`0.0499`) matching non-carrier background (`0.0520`), pointing to dispersed shorter segments and weighing against a single amplified intact `6 Mb` founder copy.

### 3. Archaic Versus Derived African Tile Polarity (`Experiment C`)

Scoring the `177` public clade diagnostic SNPs (`32` transversions) in nine `1-Mb` tiles across `chr3:44–53 Mb` ([exp_c_tile_polarity_archaic.tsv](outputs/exp_c_tile_polarity_archaic.tsv)) separates ancestral archaic-shared flanks from a derived Sub-Saharan African core:

| `chr3` Tile (`Mb`) | `n` clade SNPs | Median `p_WE` | Median `p_SSA` | `Chimp` | `Altai Nean.` | `Denisova 3` | `Tianyuan` / `Ust-Ishim` / `Taforalt` | `Tunisia 4000 BCE` (`I22852`) | `Sardinian` (`HGDP00672`) | `BedouinA` (`HGDP00635`) | `Tàrrega 1348 CE` (`ROQ13`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `44–45` | `10` | `0.0096` | `0.1965` | `0.38` | `0.38` | `0.38` | `0.30 / 0.20 / 0.33` | `0.14` | `0.00` | `0.00` | `0.10` |
| `45–46` | `29` | `0.0028` | `0.2348` | `0.04` | `0.08` | `0.12` | `0.04 / 0.03 / 0.12` | `0.00` | `0.24` | `0.26` | `0.33` |
| `46–47` | `34` | `0.0020` | `0.3727` | `0.22` | `0.00` | `0.08` | `0.00 / 0.00 / 0.00` | `0.32` | `0.50` | `0.44` | `0.15` |
| `47–48` | `26` | `0.0018` | `0.1596` | `0.05` | `0.00` | `0.15` | `0.00 / 0.00 / 0.00` | `0.47` | `0.85` | `0.42` | `0.08` |
| `48–49` | `21` | `0.0020` | `0.1469` | `0.00` | `0.00` | `0.00` | `0.00 / 0.00 / 0.00` | `0.25` | `0.62` | `0.31` | `0.00` |
| `49–50` | `3` | `0.0014` | `0.2120` | `0.00` | `0.00` | `0.00` | `0.00 / 0.00 / 0.00` | `0.00` | `0.00` | `0.00` | `0.00` |
| `50–51` | `6` | `0.0030` | `0.1522` | `0.33` | `0.00` | `0.00` | `0.00 / 0.00 / 0.00` | `0.00` | `0.67` | `0.00` | `0.00` |
| `51–52` | `15` | `0.0053` | `0.1406` | `0.30` | `0.40` | `0.40` | `0.50 / 0.00 / 0.00` | `0.50` | `0.80` | `0.00` | `0.85` |
| `52–53` | `33` | `0.0040` | `0.3705` | `0.43` | `0.60` | `0.62` | `0.00 / 0.00 / 0.00` | `0.00` | `0.12` | `0.33` | `0.03` |

Across `46–51 Mb`, Altai Neanderthal, Vindija Neanderthal, Tianyuan, Ust-Ishim, and Taforalt carry `0.0000` clade alleles, distinguishing the derived African core from the ancestral archaic-shared `44–45 Mb` and `51–53 Mb` flanks.

### 4. Global Ancient Census, `19`-Panel Network, and Phased Medieval Jews (`Experiment D`)

Screening `12,012` scorable ancient individuals (`AADR v66.p1` + `Carrión et al. Cell 2026`), `5,328` scorable records inside the `19`-panel `genetic-networks` release (`ef9e070`), and `35` phased diploid medieval Jewish genomes ([exp_d_region_summary.tsv](outputs/exp_d_region_summary.tsv), [exp_d_panel19_summary.tsv](outputs/exp_d_panel19_summary.tsv), [exp_d_network19_top50.tsv](outputs/exp_d_network19_top50.tsv), [exp_d_ancient_global_carriers.tsv](outputs/exp_d_ancient_global_carriers.tsv), [exp_d_medieval_jewish_phased.tsv](outputs/exp_d_medieval_jewish_phased.tsv), [exp_d_roq13_public_comparison.tsv](outputs/exp_d_roq13_public_comparison.tsv)) yields three converging observations:

1. **Global ancient distribution:** Outside Sub-Saharan Africa (`4/128` full `44–52 Mb` ancient carriers, `24` partial; `86/602 = 14.3%` full and `21/602 = 3.5%` core in modern Sub-Saharan Africa) and historic African-diaspora burials (`Catoctin Furnace`, `Saint Martin`, `Colonial Mexico`), **`4035–3804 calBCE` Late Neolithic Tunisia (`I22852.AG`, Hergla)** stands out as the earliest ancient non-Sub-Saharan burial carrying the derived `46–52 Mb` core (`draw_frac_core = 0.3607`, `Z = +34.15`; `46–47 Mb = 0.32`, `47–48 Mb = 0.47`, `48–49 Mb = 0.25`, `51–52 Mb = 0.50`). Zero intact `46–52 Mb` core carriers appear across `5,540` Central/North/East European, `1,786` Balkan/Carpathian, `1,015` Italy/Iberia/West Mediterranean, `674` Anatolian/Aegean/Caucasus/Iranian, or `317` Levantine ancient burials.
2. **`19`-panel historical network (`ef9e070`):** Zero intact core or full-block carriers appear across all `19` regional panels (`0 / 5,328` scorable records; `0/396` in `jewish`, `0/333` in `punic_greek_med`, `0/179` in `roman_iberia`, `0/163` in `roman_italy`, `0/147` in `medieval_mediterranean`). The highest derived-core sub-fragment inside the `19`-panel network occurs in Imperial Roman `R70.SG` (`ANAS necropolis, Rome`, `200 CE`, `Italy_Lazio_ImperialRoman_Roman-oLevant`, `Z = +21.24`, `draw_frac_core = 0.2125`, `46–47 Mb = 0.32`, `47–48 Mb = 0.35`, `19.2%` transversion match across `26` TVs), representing a shorter `~2 Mb` derived sub-block inside Roman-era Levantine-shifted Lazio.
3. **Phased medieval Jewish burials (`Erfurt`, `Tàrrega`, `Norwich`):** Among all `35` phased diploid medieval Jewish genomes, `1348 CE` Tàrrega Catalan Jew **`ROQ13`** leads on the public clade (`29/172` hits vs next-highest Erfurt `I13865.AG` `8/176` and `0/177` in all three `1190 CE` Norwich burials). Per-`1-Mb` haplotype matching shows `ROQ13` carries the right-half `49–52 Mb` Mediterranean segment (`169/169 = 100.0%` exact phased identity to `HGDP00672.DG` and `100.0%` diploid compatibility with `HGDP00635.DG` on `49–50 Mb`; `96.7%` identity to `4000 BCE` Tunisia `I22852.AG` and `100.0%` compatibility with `HGDP00635.DG` on `50–51 Mb`; `11/13 = 84.6%` clade alleles on `51–52 Mb`) alongside a `9/27` (`33.3%`) hit cluster on `45–46 Mb`, without the central `47–49 Mb` derived core (`2/46`).

## Interpretation Bounds

- Genome-wide Afro-Mediterranean enrichment in `GH_272` over `1000G` `CEU` and `TSI` aligns with historical African-to-Mediterranean gene flow predating the medieval Ashkenazi founder bottleneck; differential drift during the bottleneck amplified certain autosomal pockets to `4%–10%` and left the intact `chr3p21.31` `46–52 Mb` haplotype below `~0.6%–1.1%` in public Ashkenazi arrays.
- Recombination suppression across `chr3p21.31` preserves multi-megabase physical tracts over millennia, leaving the exact century of original African-to-Mediterranean transfer underdetermined by physical haplotype length alone.
- Zero opposing homozygotes against `HGDP00672.DG` on narrow sub-windows (`18–30` array SNPs in `47–49.3 Mb`) marks diploid allele compatibility; dense whole-genome sequencing of living Jewish carriers is required to resolve phased identity-by-descent across `44–53 Mb` at sub-percent frequency.

## Verification and Provenance

- [DESIGN.md](DESIGN.md) · [stage.sh](stage.sh) · [run_afro_med_study.py](run_afro_med_study.py) · [plot_figures.py](plot_figures.py) · [outputs/inputs.tsv](outputs/inputs.tsv) · [outputs/validation_gates.tsv](outputs/validation_gates.tsv) · [outputs/exp_a_genome_enrichment.tsv](outputs/exp_a_genome_enrichment.tsv) · [outputs/exp_a_top_loci_22chr.tsv](outputs/exp_a_top_loci_22chr.tsv) · [outputs/exp_b_diaspora_ibs0_summary.tsv](outputs/exp_b_diaspora_ibs0_summary.tsv) · [outputs/exp_b_top_ibs0_individuals.tsv](outputs/exp_b_top_ibs0_individuals.tsv) · [outputs/exp_b_chr3_afrenrich_gh272_vs_eur.tsv](outputs/exp_b_chr3_afrenrich_gh272_vs_eur.tsv) · [outputs/exp_c_tile_polarity_archaic.tsv](outputs/exp_c_tile_polarity_archaic.tsv) · [outputs/exp_d_hgdp_controls.tsv](outputs/exp_d_hgdp_controls.tsv) · [outputs/exp_d_region_summary.tsv](outputs/exp_d_region_summary.tsv) · [outputs/exp_d_panel19_summary.tsv](outputs/exp_d_panel19_summary.tsv) · [outputs/exp_d_network19_top50.tsv](outputs/exp_d_network19_top50.tsv) · [outputs/exp_d_ancient_global_carriers.tsv](outputs/exp_d_ancient_global_carriers.tsv) · [outputs/exp_d_medieval_jewish_phased.tsv](outputs/exp_d_medieval_jewish_phased.tsv) · [outputs/exp_d_roq13_public_comparison.tsv](outputs/exp_d_roq13_public_comparison.tsv)

Run offline verification from the repository root:

```bash
python3 -B medieval_jewish_diaspora/09_afro_mediterranean_haplotypes/verify.py
```
