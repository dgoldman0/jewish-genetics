# Study 5: 1190 CE Norwich Diploid Network, Bilateral Modern Diaspora Overlap, Admixture Chronology, and 3-Way Haplotype Triangulation

## Summary

Study 5 completes four analyses across the 1190 CE Norwich (Chapelfield well, `PRJEB55223`), 1348 CE Tàrrega (`PRJEB107193`), and 14th-century Erfurt (`AADR v66.p1`) medieval Jewish assemblages:

1. **Resolution of `AADR v66.p1`'s Norwich transition artifact and 3-site diploid `ancIBD` network (`37` imputed genomes):** Forensic BAM inspection of five `PRJEB55223` Norwich genomes (`SB605.SG` `4.92×`, `SB676.SG` `6.20×`, `SB696.SG` `0.32×`, `SB606.SG` `0.16×`, `SB671.SG` `0.19×`; `SB604.SG` `42 GB` download was halted due to ENA throughput throttling) identified the exact mechanism behind `AADR v66.p1`'s `-4.4%` Norwich transition bias: the deposited `*_recalibrated.bam` files carry `ATLAS`/PMD base-quality recalibration that caps interior `C/T` (`T`) and `G/A` (`A`) alternate alleles at `BQ = 26–29`, causing standard `Q >= 30` pseudohaploid calling to discard `~90%` of alternate alleles at `C/T` and `G/A` sites (`p_0 = 0.000–0.019` vs. `0.161` in Erfurt). Masking `>= 2 bp` terminal bases to `BQ = 2` and calling at `-q 30 -Q 20` (`GLIMPSE2 --mapq 30 --baseq 20`) restored `C/T + G/A` alternate rates to `16.3–17.1%` (`|Ti - Tv| <= 0.0040`) across all four UDG-half Norwich BAMs and shifted all-SNP `Norwich_clean` `qpAdm` (`Lebanon_Roman + Spain_LateAntiquity + Canary_Guanche`) from `chi^2 = 488.45` (`p < 10^-90`) to `chi^2 = 8.84` (`p = 0.785`; `65.9%` Levantine, `31.5%` Western European, `2.6%` North African, `0%` Slavic), matching transversions (`p = 0.465`). Across the three unrelated imputed Norwich lineages (`SB605.SG`, `SB676.SG`, `SB696.SG`), official `ancIBD v0.8` (`>= 8 cM`) shows strong Anglo-Norman / northern-French haplotype affinity specifically with **`Erfurt_I14852` (`58.0 cM` mean, `3.3×` higher than `I14852 × Erfurt_ME_core` `17.5 cM`, up to `90.1 cM` with `SB676.SG`)**, **`Erfurt_ME_core` (`31.2 cM`)**, and **`Tarrega_West` (`27.5 cM`, up to `89.3 cM` for `ROQ7 × SB676.SG`)**, contrasting sharply with **`Tarrega_Iberian` (`5.8 cM`, `4.7×` lower)** and **`Erfurt_EU` (`10.1 cM`)**.
2. **Bilateral modern Ashkenazi founder sharing (`37 × 272` controls) and `Behar 2013` global diaspora profiles:** Across `272` living Gladstein–Hammer Ashkenazi controls (`126,842` aligned LD SNPs), diploid IBD sharing orders cleanly as `Erfurt_ME_core` (`14.41 cM/AJ`) > `Norwich_1190` (`7.92 cM/AJ` across `SB605/SB676/SB696`) > `Erfurt_I14852` (`5.84 cM/AJ`) > `Erfurt_EU` (`4.60 cM/AJ`) ≈ `ROQ7` (`4.46 cM/AJ`) > `ROQ4` (`2.15 cM/AJ`) > `ROQ1` (`1.61 cM/AJ`) > `Tarrega_Iberian` (`0.71 cM/AJ`). Partitioning `ROQ7`'s `119` segments (`1,213.9 cM`, `97/272` controls) across the `1,183 cM` (`33.4%`) `ROQ7 × I14852` `IBD1` tracts shows `36` segments (`381.5 cM`, `27.8%` exact-locus co-matching to the same living control as `I14852`) inside `IBD1` and **`83` independent segments (`832.4 cM`, `73/272` controls, `0.0%` exact-locus co-matching to `I14852`) outside `IBD1`**. Both the shared paternal (`4.20 cM/AJ`-equivalent) and unshared maternal (`4.60 cM/AJ`-equivalent) sides of `ROQ7` contribute equally to modern Ashkenazi sharing. On `Behar 2013` (`154,998` SNPs, `Yoruba` outgroup), `FranceJewF` ranks `#1` by outgroup `f_3` for `Erfurt_ME_core` (`0.05617`), `Erfurt_I14852` (`0.05516`), `Norwich_1190_clean` (`0.05512`), and `Western_Bridge` (`0.05497`), `Ashkenazi_East` ranks `#1` for `Erfurt_EU` (`0.05524`), and `Tarrega_Iberian` sits flat between Ashkenazi and Sephardic Jews (`AshkE_over_Seph Z = +0.09`, `FranceJewF_over_Seph Z = -0.20`).
3. **Multi-epoch chronology (`DATES v4010` + `ancIBD` coalescence):** Official Moorjani Lab `DATES v4010` weighted-covariance fits (`28 yrs/gen`, leave-one-chromosome-out jackknife) separate three historical epochs across the three sites: (a) **Classical antiquity** Mediterranean/North African–European admixture (`Mozabite_DG` vs. `French_DG`/`Spanish_DG`, `NRMSD = 0.32–0.39`, `Z = 2.97–3.84`) converging across 1190 CE `Norwich_clean` (`39.9 ± 10.4 gen` -> `73 CE`), `Tarrega_Iberian` (`50.0 ± 16.8 gen` -> `52 BCE`), `Tarrega_Pooled` (`54.5 ± 16.3 gen` -> `177 BCE`), and `Erfurt_ME_core` (`60.9 ± 20.2 gen` -> `355 BCE`), weighing against late-medieval post-1000 CE North African influx; (b) an **early-medieval** East Asian pulse entering `Erfurt_EU` (`Han` vs. `French_DG`: `26.4 ± 8.9 gen` -> `612 CE`, `NRMSD = 0.211`, `Z = 2.96`; vs. `Erfurt_ME_core`: `24.0 ± 10.2 gen` -> `678 CE`, `NRMSD = 0.239`); and (c) a **medieval** Slavic pulse entering `Erfurt_EU` (`Poland_EarlySlav` vs. `Erfurt_ME_core`: `11.1 ± 7.4 gen` -> `1040 CE`, `NRMSD = 0.542`), matching exponential-tail `ancIBD` coalescence dates (`~800–900 CE` cross-site links across Norwich, Tàrrega West, and Erfurt; `~970–1036 CE` within-site bottlenecks).
4. **3-way haplotype triangulation and `ROQ7` Y-DNA `E2` audit:** Scoring `ROQ7`'s Mendelian-deconvolved parental haplotypes (`H_pat` vs. `H_mat`; allele-orientation gate on `118,956` `I14852` homozygotes: `H_pat` mismatch `0.00026`, `H_mat` mismatch `0.09208`) inside every `ROQ7 × (Erfurt_ME + Norwich_1190)` `ancIBD` tract overlapping `ROQ7 × I14852` identifies both **paternal (`I14852`-shared) 3-way co-inheritance** (`I14737` `chr17` `9.1 cM`, `H_pat = 0.49%` vs. `H_mat = 6.23%`; `I14739` `chr14` `9.3 cM`, `1.15%` vs. `5.32%`; 1190 CE Norwich `SB676.SG` `chr12` `15.4 cM`, `2.01%` vs. `12.46%`) and **independent maternal (`H_mat`) sharing** (`I13870` `chr3` `25.3 cM`, `H_mat = 0.65%` vs. `H_pat = 11.59%`; `I13865` `chr16` `18.1 cM`, `0.80%` vs. `4.44%`; `I13870` `chr4` `17.5 cM`, `2.26%` vs. `9.71%`; `I14850` `chr16` `9.9 cM`, `1.03%` vs. `6.90%`). `ROQ7`'s Y chromosome carries `34` derived `E2` markers (`10` transversions, `49` derived reads, `0` ancestral reads) with no derived sub-branch markers beyond basal `E2` at `~0.55×` `chrY` depth.

---

## 1. Gate 1 & Archive QC: Resolving `PRJEB55223` / `AADR v66.p1` Norwich Artifacts

Two archive-level properties of the public 1190 CE Norwich Chapelfield genomes (`PRJEB55223`, Brace et al. 2022) emerged during Stage 1 QC ([`norwich_damage_and_aadr_gate.tsv`](outputs/norwich_damage_and_aadr_gate.tsv), [`norwich_imputation_qc.tsv`](outputs/norwich_imputation_qc.tsv), [`uhmm_norwich_summary.tsv`](outputs/uhmm_norwich_summary.tsv)):

### 1.1 Cause and Fix of `AADR v66.p1`'s `-4.4%` Norwich Transition Bias

Inspection of interior read positions (`>= 3 bp` from read ends) in `PRJEB55223` `*_recalibrated.bam` files showed that `ATLAS`/PMD base-quality recalibration capped `T` calls at `C/T` sites and `A` calls at `G/A` sites to `BQ = 26–29` (`0%` reaching `BQ >= 30`), alongside `BQ = 35–41` on reference `C`/`G` calls. Standard `Q >= 30` pseudohaploid calling in `AADR v66.p1` therefore dropped `~90–100%` of alternate calls at `C/T` and `G/A` transitions (`p_0 = 0.0000–0.0191`). Masking terminal damaged bases (`trim_bp = 2 bp` for UDG-half libraries, `7 bp` for non-UDG `SB671.SG`) to `BQ = 2` and calling at `-q 30 -Q 20` eliminated the transition deficit across all four UDG-half genomes:

| Sample | Depth | Library (`5' C->T p1 / p2`) | Clean `2M` SNPs | AADR `C/T+G/A` `p_0` | Clean `C/T+G/A` `p_0` | AADR `Ti - Tv` | Clean `Ti - Tv` | TV Conc. | `GLIMPSE2` `GP >= 0.99` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `SB605.SG` | `4.92×` (F) | UDG-half (`10.4% / 0.87%`) | `1,138,084` | `0.0123` | `0.1669` | `-0.0544` | `+0.0026` | `0.9292` | `99.15%` |
| `SB676.SG` | `6.20×` (M) | UDG-half (`12.3% / 1.21%`) | `1,143,155` | `0.0191` | `0.1706` | `-0.0508` | `+0.0022` | `0.9184` | `99.35%` |
| `SB696.SG` | `0.32×` (M) | UDG-half (`16.3% / 0.96%`) | `341,240` | `0.0001` | `0.1628` | `-0.0643` | `+0.0007` | `0.9899` | `83.76%` |
| `SB606.SG` | `0.16×` (F) | UDG-half (`5.9% / 0.58%`) | `176,543` | `0.0157` | `0.1672` | `-0.0676` | `-0.0040` | `0.9952` | `69.35%` |
| `SB671.SG` | `0.19×` (F) | non-UDG (`23.6% / 12.0%`) | `174,105` | `0.0000` | `0.0086` | `-0.0759` | `-0.0747` | `0.9943` | `63.62%` |

*(Non-UDG `SB671.SG` retained `ATLAS` down-recalibration below `Q = 20` on interior `C/T` and `G/A` mismatches and is excluded from all allele-frequency and `ADMIXTOOLS` tests.)*

### 1.2 Genomic Identity Among `SB605.SG`, `SB606.SG`, and `SB671.SG` in `PRJEB55223` / `AADR`

Raw unimputed transversion mismatch checks across all `22` autosomes show that `SB605.SG`, `SB606.SG`, and `SB671.SG` are genetically identical across the entire autosome (`SB605 × SB606` TV `p_0 = 0.0799`, `SB605 × SB671` TV `p_0 = 0.0777` vs. unrelated `SB605 × SB676` `0.1564`, ratio `0.50–0.51`; opposite-allele rates at `SB605` `GP >= 0.99` homozygotes `0.00479` for `SB606` across `15,026` TV SNPs and `0.00243` for `SB671` across `15,612` TV SNPs vs. `0.132–0.136` for unrelated `SB696` and `SB676`). Independent `GLIMPSE2` imputation recovers `3,501–3,518 cM` in `ancIBD` and `3,524–3,538 cM` `IBD2` (`0 cM` `IBD0`) in `uHMM` across all three pairs. Distinct library damage profiles (`5.9%` UDG-half, `10.4%` UDG-half, `23.6%` non-UDG) distinguish them as independent library preparations (consistent with commingled skeletal elements of one individual or identical multiples). All Norwich population summaries (`Norwich_1190`, `Norwich_clean`) therefore retain only the three mutually unrelated lineages **`SB605.SG` (`4.92×`, F)**, **`SB676.SG` (`6.20×`, M)**, and **`SB696.SG` (`0.32×`, M)**, treating `SB606.SG` and `SB671.SG` strictly as `0.16–0.19×` `GLIMPSE2` replication controls.

### 1.3 Clean Norwich `ADMIXTOOLS` `qpWave` and `qpAdm`

Replacing `Norwich_AADR_raw` with `Norwich_clean` (`SB605`, `SB676`, `SB696`) resolves the `qpAdm` all-SNP breakdown completely ([`norwich_clean_qpwave_qpadm.tsv`](outputs/norwich_clean_qpwave_qpadm.tsv)):

| Target / Test | SNP Set | Model / Comparator | `dof` | `chi^2` | `p`-value | Weights (`± SE`) |
|---|---|---|---:|---:|---:|---|
| `Norwich_AADR_raw` (`qpAdm`) | All | `LebRom + SpainLA + Guanche` | `13` | `488.45` | `< 10^-90` | `-0.038, 0.524, 0.514` (artifact) |
| `Norwich_clean` (`qpAdm`) | All | `LebRom + SpainLA + Guanche` | `13` | `8.84` | **`0.785`** | `0.659 ± 0.039`, `0.315 ± 0.033`, `0.026 ± 0.019` |
| `Norwich_clean` (`qpAdm`) | TV | `LebRom + SpainLA + Guanche` | `13` | `12.78` | **`0.465`** | `0.683 ± 0.058`, `0.287 ± 0.051`, `0.030 ± 0.027` |
| `Norwich_clean` (`qpAdm`) | All | `LebRom + ItaMed + Guanche` | `13` | `6.14` | **`0.941`** | `0.320 ± 0.070`, `0.613 ± 0.062`, `0.066 ± 0.018` |
| `Norwich_clean` (`qpAdm`) | All | `4way (+ Poland_EarlySlav)` | `12` | `13.64` | **`0.324`** | Slavic = `-0.033 ± 0.070` (`TV: +0.013 ± 0.114`) |
| `Norwich_clean` vs. `Tarrega_West` (`qpWave`) | All / TV | `R22_highres` | `21` | `11.93 / 17.97` | **`0.941 / 0.651`** | Cladal |
| `Norwich_clean` vs. `Erfurt_I14852` (`qpWave`) | All / TV | `R22_highres` | `21` | `24.62 / 26.18` | **`0.264 / 0.200`** | Cladal |
| `Norwich_clean` vs. `Tarrega_Iberian` (`qpWave`) | All / TV | `R22_highres` | `21` | `23.61 / 23.32` | **`0.312 / 0.327`** | Cladal |
| `Norwich_clean` vs. `Erfurt_ME_core` (`qpWave`) | All / TV | `R22_highres` | `21` | `26.56 / 42.00` | `0.186 / 0.004` | Mild TV divergence |
| `Norwich_clean` vs. `Erfurt_EU` (`qpWave`) | All / TV | `R22_highres` | `21` | `172.27 / 95.57` | **`9.4×10^-26 / 1.7×10^-11`** | Strongly distinct |

---

## 2. Complete `6 × 6` Three-Site Diploid `ancIBD` Network

Integrating 1190 CE Norwich into the 32-genome Tàrrega + Erfurt diploid network (`37` imputed genomes, [`strata_6x6_ancibd_matrix.tsv`](outputs/strata_6x6_ancibd_matrix.tsv), [`ancibd_3site_pair_summary.tsv`](outputs/ancibd_3site_pair_summary.tsv)) directly anchors the Western/Franco-Ashkenazi strata to 12th-century Anglo-Norman Jewry:

| Stratum Pair (`>= 8 cM`, close kin excluded) | Pairs | Mean IBD (`cM`) | Median (`cM`) | Max (`cM`) | Mean `>= 12 cM` | Frac. Pairs `>= 8 cM` |
|---|---:|---:|---:|---:|---:|---:|
| `Norwich_1190 × Norwich_1190` | `3` | **`267.41`** | `229.70` | `380.44` | `176.48` | `1.000` |
| **`Erfurt_I14852 × Norwich_1190`** | `3` | **`58.01`** | `46.65` | `90.09` (`SB676`) | `28.87` | `1.000` |
| **`Erfurt_ME_core × Norwich_1190`** | `36` | **`31.22`** | `32.45` | `99.63` (`SB605×I14736`) | `12.97` | `0.917` |
| **`Tarrega_West × Norwich_1190`** | `9` | **`27.48`** | `13.27` | `89.29` (`SB676×ROQ7`) | `13.30` | `0.778` |
| `Erfurt_EU × Norwich_1190` | `33` | `10.13` | `0.00` | `74.64` | `3.33` | `0.424` |
| **`Tarrega_Iberian × Norwich_1190`** | `9` | **`5.84`** | `0.00` | `23.81` | `1.36` | `0.444` |
| `Erfurt_I14852 × Erfurt_ME_core` (ref.) | `12` | `17.50` | `16.45` | `42.10` | `2.08` | `0.917` |
| `Tarrega_West × Erfurt_ME_core` (ref.) | `36` | `17.76` | `14.88` | `80.20` | `6.64` | `0.639` |
| `Tarrega_West × Tarrega_Iberian` (ref.) | `9` | `3.51` | `0.00` | `11.13` | `0.00` | `0.333` |

`Erfurt_I14852` shares `3.3×` more diploid `ancIBD` with 1190 CE Norwich (`58.0 cM`; `100%` of unrelated Norwich pairs, including `90.1 cM` with `SB676.SG` and `46.7 cM` with `SB696.SG`) than with her own 14th-century `Erfurt_ME_core` neighbors (`17.5 cM`). Likewise, `Tarrega_West` (`ROQ4`, `ROQ5`, `ROQ7`) shares `4.7×` more IBD with 1190 CE Norwich (`27.5 cM`, including `89.3 cM` for `ROQ7 × SB676.SG` and `55.6 cM` for `ROQ7 × SB696.SG`) than `Tarrega_Iberian` shares with Norwich (`5.8 cM`), and `7.8×` more than `Tarrega_West` shares with its own `Tarrega_Iberian` co-burials (`3.5 cM`). This pattern favors an origin for the `ROQ7 × I14852` / `Tarrega_West` lineage in the wider northern-French / Anglo-Norman Jewish network linked to 1190 CE Norwich.

![Gate 1 Norwich resolution and 6x6 diploid ancIBD matrix](figures/fig1_norwich_3site_network_and_gate1.png)

---

## 3. Bilateral Modern Ashkenazi Overlap (`272` Controls) & `Behar 2013` Global Diaspora

### 3.1 Modern Ashkenazi Sharing Across All 37 Imputed Genomes

Exact two-state diploid Cotterman HMM scoring across `272` public Gladstein–Hammer living Ashkenazi controls (`126,842` aligned LD SNPs, allele-frequency alignment `r = 0.9733`, [`imputed38_aj272_ibd_summary.tsv`](outputs/imputed38_aj272_ibd_summary.tsv)) shows a monotonic gradient from `Erfurt_ME_core` through `Norwich_1190` and `Western_Bridge` down to `Tarrega_Iberian`:

- `Erfurt_ME_core` (`n = 12`): **`14.41 cM/AJ`** (`>= 8 cM`; `194.4/272` controls matched, `80.7` segments `>= 12 cM`).
- `Norwich_1190` (`SB605/SB676/SB696`, `n = 3`): **`7.92 cM/AJ`** (`9.26`, `7.73`, `6.77 cM/AJ`; `149.0/272` controls).
- `Erfurt_I14852.AG.TW` (`n = 1`): **`5.84 cM/AJ`** (`115/272` controls, `150` segments, `1,588.2 cM`).
- `Erfurt_EU` (`n = 11`): **`4.60 cM/AJ`** (`95.2/272` controls).
- `Tarrega_West` (`n = 3`): **`2.38 cM/AJ`** mean—driven by **`ROQ7` (`4.46 cM/AJ`, `97/272` controls, `119` segments, `1,213.9 cM`)** and **`ROQ4` (`2.15 cM/AJ`, `51/272` controls)**, with `ROQ5` (`0.52 cM/AJ`) and `ROQ1` (`1.61 cM/AJ`) lower.
- `Tarrega_Iberian` (`ROQ2/3/13`, `n = 3`): **`0.71 cM/AJ`** (`19.0/272` controls, `2.3` segments `>= 12 cM`).

### 3.2 Bilateral Partition of `ROQ7` vs. `I14852` Modern Ashkenazi Overlap

Exact chromosomal-locus co-matching (`>= 4 cM` overlap to the identical living Ashkenazi control, [`roq7_i14852_aj272_overlap.tsv`](outputs/roq7_i14852_aj272_overlap.tsv)) separates shared `ROQ7 × I14852` descent from independent bilateral sharing:

| Comparison (`>= 8 cM`) | Segs `A` (`cM`) | Segs `B` (`cM`) | AJ Controls `A` / `B` / Both | Exact-Locus Co-Match `A in B` |
|---|---:|---:|---:|---:|
| `CTRL_PO` (`I13869 × I14904`, positive control) | `127` (`1,330 cM`) | `115` (`1,223 cM`) | `100 / 97 / 53` | **`37.8%`** (`48/127`) |
| **`ROQ7 vs. I14852` INSIDE `IBD1` (`33.4%`)** | **`36` (`381.5 cM`)** | `39` (`415.8 cM`) | `36 / 37 / 13` | **`27.8%`** (`10/36`) |
| **`ROQ7 vs. I14852` OUTSIDE `IBD1` (`66.6%`)** | **`83` (`832.4 cM`)** | `111` (`1,172.4 cM`) | `73 / 89 / 29` | **`0.0%`** (`0/83`) |
| `Norwich SB676 vs. I14852` | `207` (`2,102 cM`) | `150` (`1,588 cM`) | `151 / 115 / 69` | **`3.9%`** (`8/207`, `5.3%` of `I14852`) |
| `CTRL_UNREL` (`I13867 × I14736`, Erfurt-ME) | `312` (`3,283 cM`) | `209` (`2,230 cM`) | `190 / 137 / 95` | `1.0%` (`3/312`) |

Inside the `1,183 cM` `ROQ7 × I14852` `IBD1` mask, `27.8%` (`10/36`) of `ROQ7`'s Ashkenazi segments co-match the exact same living Ashkenazi individual at the same genomic coordinates as `I14852`. Outside `IBD1` (`66.6%` of the autosome), `ROQ7` carries `83` additional diploid segments (`832.4 cM`, `12` segments `>= 12 cM`, `73/272` controls) with `0/83` co-matching `I14852` at the same locus. Normalized per unit genome length, `ROQ7`'s modern Ashkenazi sharing outside `IBD1` (`4.60 cM/AJ`-equivalent) matches his sharing inside `IBD1` (`4.20 cM/AJ`-equivalent), showing that both the shared paternal branch and the unshared maternal branch of `ROQ7` drew equivalently from the medieval Ashkenazi founder pool.

### 3.3 `Behar 2013` Global Modern Jewish Diaspora Profile

On `154,998` autosomal SNPs (`Yoruba` outgroup, [`behar2013_strata_f3_f4.tsv`](outputs/behar2013_strata_f3_f4.tsv)), outgroup `f_3` and diagnostic `f_4(Yoruba, Stratum; C, D)` Z-scores position every medieval stratum relative to living Ashkenazi, French, Italian, Sephardic, Maghrebi, and Middle Eastern Jewish communities:

- **`Erfurt_ME_core`**, **`Norwich_1190_clean`**, **`Erfurt_I14852`**, and **`Western_Bridge`** all take **`FranceJewF`** as their `#1` modern Jewish population by outgroup `f_3` (`0.05617`, `0.05512`, `0.05516`, `0.05497`) and show positive `f_4` affinity toward Ashkenazi/French Jews over Sephardic Jews (`Erfurt_ME_core Z = +8.53` to `+11.21`; `Norwich_1190_clean Z = +4.40` to `+4.65`; `Western_Bridge Z = +2.56 / +2.58`; `Tarrega_West_noROQ7 AshkE_over_Seph Z = +2.51`).
- **`Erfurt_EU`** peaks on **`Ashkenazi_East`** (`f_3 = 0.05524`) with positive `AshkE_over_Seph` (`Z = +5.63`) and negative `AshkW_over_AshkE` (`Z = -1.70`) and `ItalyJew_over_AshkE` (`Z = -2.69`), reflecting its Slavic/Eastern European stream.
- **`Tarrega_Iberian`** peaks weakly on `ItalyJew` (`0.05426`) and is symmetrically neutral between Ashkenazi/French and Sephardic Jews (`AshkE_over_Seph Z = +0.09`, `AshkW_over_Seph Z = +0.16`, `FranceJewF_over_Seph Z = -0.20`), alongside strong separation from Maghrebi Jews (`Seph_over_Maghrebi Z = +8.80`).

![Diploid modern Ashkenazi sharing, bilateral ROQ7/I14852 overlap, and Behar 2013 diaspora f4](figures/fig2_modern_diaspora_and_aj272_overlap.png)

---

## 4. Multi-Epoch Chronology (`DATES v4010` + `ancIBD` Coalescence)

Combining official Moorjani Lab `DATES v4010` admixture LD decay (`28 yrs/gen`, leave-one-chromosome-out jackknife, [`dates_v4010_results.tsv`](outputs/dates_v4010_results.tsv), [`dates_fit_curves.tsv`](outputs/dates_fit_curves.tsv)) with exponential-tail `ancIBD >= 8 cM` coalescence timing ([`ibd_divergence_timing.tsv`](outputs/ibd_divergence_timing.tsv)) yields a coherent four-stage chronological sequence:

| Method & Test (`run_id` / Pair) | Target / Epoch | `Mean ± SE` (`gen`) | `Z` / `NRMSD` | Calendar Date (`95% CI`) |
|---|---|---:|---:|---|
| `DATES`: `ErfME_MozDG_vs_FrDG` | `Erfurt_ME_core` Med./NAf | `60.9 ± 20.2` | `3.02 / 0.318` | `355 BCE` (`1462 BCE – 752 CE`) |
| `DATES`: `TarPool_MozDG_vs_SpaDG` | `Tarrega_Pooled` Med./NAf | `54.5 ± 16.3` | `3.34 / 0.361` | `177 BCE` (`1073 BCE – 719 CE`) |
| `DATES`: `TarIbe_MozDG_vs_SpaDG` | `Tarrega_Iberian` Med./NAf | `50.0 ± 16.8` | `2.97 / 0.391` | `52 BCE` (`976 BCE – 872 CE`) |
| `DATES`: `NorClean_MozDG_vs_FrDG` | `Norwich_clean` (1190) Med./NAf | `39.9 ± 10.4` | `3.84 / 0.362` | `73 CE` (`498 BCE – 643 CE`) |
| `DATES`: `ErfEU_Han_vs_FrenchDG` | `Erfurt_EU` East Asian (`3%`) | `26.4 ± 8.9` | `2.96 / 0.211` | `612 CE` (`123 – 1100 CE`) |
| `DATES`: `ErfEU_Han_vs_ErfME` | `Erfurt_EU` East Asian (`3%`) | `24.0 ± 10.2` | `2.36 / 0.239` | `678 CE` (`118 – 1237 CE`) |
| `DATES`: `ErfEU_Slav_vs_ErfME` | `Erfurt_EU` Slavic (`28%`) | `11.1 ± 7.4` | `1.51 / 0.542` | `1040 CE` (`636 – 1444 CE`) |
| `DATES` neg. controls (`CTRL_ErfME_Slav`, `CTRL_TarIbe_Slav`) | Flat noise controls | `8.8`, `2.9` | `0.00–0.03 / 3.39–3.97` | Unfitted (`NRMSD > 3.3`) |
| `ancIBD` coal.: `Erfurt_ME × Erfurt_EU` (`n = 107`) | Cross-stratum coalescence | `19.8` (`16.4–24.6`) | — | `795 CE` (`661 – 891 CE`) |
| `ancIBD` coal.: `Erfurt_ME × Norwich_1190` (`n = 100`) | Cross-site coalescence | `12.6` (`10.1–16.0`) | — | `837 CE` (`742 – 907 CE`) |
| `ancIBD` coal.: `Tarrega_West × Erfurt_ME` (`n = 59`) | Cross-site coalescence | `17.6` (`13.5–24.4`) | — | `856 CE` (`667 – 972 CE`) |
| `ancIBD` coal.: `Erfurt_I14852 × Norwich_1190` (`n = 15`) | Cross-site coalescence | `11.1` (`7.1–18.9`) | — | `880 CE` (`661 – 991 CE`) |
| `ancIBD` coal.: `Tarrega_West × Norwich_1190` (`n = 21`) | Cross-site coalescence | `10.4` (`6.5–17.9`) | — | `898 CE` (`689 – 1008 CE`) |
| `ancIBD` coal.: Within `Norwich_1190` (`n = 56`) | Local bottleneck | `7.9` (`6.1–10.7`) | — | `969 CE` (`890 – 1019 CE`) |
| `ancIBD` coal.: Within `Erfurt_ME_core` (`n = 356`) | Local bottleneck | `11.9` (`10.8–13.5`) | — | `1016 CE` (`972 – 1048 CE`) |
| `ancIBD` coal.: Within `Erfurt_EU` (`n = 179`) | Local bottleneck | `11.2` (`9.3–13.7`) | — | `1036 CE` (`966 – 1090 CE`) |

*(Note on `DATES` precision: small `n = 3–11` ancient pseudohaploid cohorts yield broad jackknife confidence intervals, particularly when contrasting closely related ancient Mediterranean sources such as `Lebanon_Roman` vs. `Spain_LateAntiquity`. Using high-depth diploid `Mozabite_DG` vs. `French_DG`/`Spanish_DG` captures the combined Levantine/North African vs. Western European contrast with crisp exponential decay `NRMSD = 0.32–0.39` across all three sites, placing the shared Mediterranean/North African admixture in Classical antiquity and excluding late-medieval post-1000 CE Maghrebi admixture even in `Tarrega_Iberian`. The `Erfurt_EU` Slavic fit `11.1 ± 7.4 gen` [`~1040 CE`, `NRMSD = 0.542`] aligns with Waldman et al. 2022's `~12 ± 4 gen` estimate, with larger SE reflecting pseudohaploid `Poland_EarlySlav` reference depth.)*

---

## 5. Three-Way Haplotype Triangulation (`ROQ7 × I14852 × Peers`) & `ROQ7` Y-DNA `E2`

Directly scoring `ROQ7`'s Mendelian-deconvolved parental haplotypes (`ROQ7_H_pat` shared with `I14852` vs. `ROQ7_H_mat` unshared; verified on `118,956` `I14852` homozygotes at `0.026%` vs. `9.21%` mismatch) across every `ROQ7 × (Erfurt_ME, Erfurt_EU, Norwich_1190)` `ancIBD >= 8 cM` segment intersecting `ROQ7 × I14852` ([`roq7_triangulation_audit.tsv`](outputs/roq7_triangulation_audit.tsv)) separates paternal-side co-inheritance from independent maternal-side community IBD:

| Peer (`Cohort`) | Chr | Interval (`cM`) | Len (`cM`) | `IBS0(I14852, Peer)` | `H_pat` Mismatch | `H_mat` Mismatch | Parental Side Call |
|---|---:|---|---:|---:|---:|---:|---|
| **`SB676.SG` (`Norwich_1190`)** | `12` | `92.6–108.0` | `15.4` | `0.0093` | **`2.01%`** | `12.46%` | Paternal-leaning (`6.2×` `H_pat` favor; `78%` in `IBD1`) |
| **`I14739.AG` (`Erfurt_ME`)** | `14` | `83.4–92.7` | `9.3` | `0.0116` | **`1.15%`** | `5.32%` | **`PATERNAL_I14852_SHARED`** |
| **`I14737.AG` (`Erfurt_ME`)** | `17` | `46.2–55.3` | `9.1` | **`0.0000`** | **`0.49%`** | `6.23%` | **`PATERNAL_I14852_SHARED`** |
| **`I13870.AG` (`Erfurt_ME`)** | `3` | `92.9–118.2` | **`25.3`** | `0.0452` | `11.59%` | **`0.65%`** | **`MATERNAL_UNSHARED`** (`4,184` SNPs) |
| **`I13865.AG` (`Erfurt_ME`)** | `16` | `59.0–77.0` | **`18.1`** | `0.0374` | `4.44%` | **`0.80%`** | **`MATERNAL_UNSHARED`** (`1,373` SNPs) |
| **`I13870.AG` (`Erfurt_ME`)** | `4` | `133.8–151.3` | **`17.5`** | `0.0479` | `9.71%` | **`2.26%`** | Maternal-leaning (`4.3×` `H_mat` favor) |
| **`I14850.AG` (`Erfurt_EU`)** | `16` | `81.3–91.2` | `9.9` | `0.0459` | `6.90%` | **`1.03%`** | **`MATERNAL_UNSHARED`** (`1,463` SNPs) |

The two longest `ROQ7 × Erfurt_ME_core` segments overlapping the `ROQ7 × I14852` `IBD1` tracts (`I13870` `chr3` `25.3 cM` and `I13865` `chr16` `18.1 cM`, plus `I13870` `chr4` `17.5 cM`) lie cleanly on `ROQ7`'s **maternal** (`H_mat`) chromosome, explaining why `I14852` showed `0.0 cM` `ancIBD` and `3.7–4.8%` `IBS0` against those peers at those coordinates. Concurrently, `ROQ7`'s paternal (`H_pat`) chromosome carries verified 3-way co-inherited segments linking `ROQ7`, `I14852`, `Erfurt_ME` (`I14737`, `I14739`), and 1190 CE Norwich (`SB676.SG` `chr12` `15.4 cM`, plus direct 3-way `ancIBD` overlaps with `SB696.SG` on `chr16` and `SB671.SG` on `chr9`). Together with Stage 2's `832.4 cM` of outside-`IBD1` modern Ashkenazi sharing, these results indicate that **both** of `ROQ7`'s parents belonged to the medieval Franco-Ashkenazi / Western Jewish founder network.

On the Y chromosome ([`roq7_ydna_e2_subclade.tsv`](outputs/roq7_ydna_e2_subclade.tsv), [`roq7_ydna_e2_markers.tsv`](outputs/roq7_ydna_e2_markers.tsv)), `ROQ7` carries `34` derived basal `E2` SNPs (`10` transversions, `49` derived reads, `0` ancestral reads; e.g. `CTS309`, `CTS1173`, `CTS5436`, `CTS8752`, `CTS11653`, `CTS11945`, `Z15716–Z15766`) beneath `E` (`70` SNPs, `22` TV) and `DE` (`20` SNPs). At `~0.55×` `chrY` coverage, no downstream `E2a (M41)` or `E2b (M54/M98/M85)` defining SNPs carry derived reads, placing `ROQ7` securely at `E2` without resolving internal `E2a` vs. `E2b` sub-branch placement.

![Multi-epoch DATES and IBD chronology and 3-way ROQ7 haplotype triangulation](figures/fig3_chronology_dates_and_triangulation.png)

---

## 6. Reproducibility & File Manifest

- **Pre-registered design:** [`DESIGN.md`](DESIGN.md)
- **Pipeline scripts:**
  - [`stage1_norwich_impute_and_ancibd.py`](stage1_norwich_impute_and_ancibd.py) — Norwich BAM QC, `2 bp` terminal masking, `-q 30 -Q 20` clean `2M` calling, `GLIMPSE2 v2.1.0` imputation, `37`-genome `ancIBD v0.8` & `uHMM`.
  - [`stage2_modern_diaspora_and_aj_overlap.py`](stage2_modern_diaspora_and_aj_overlap.py) — Exact diploid Cotterman `37 × 272` modern Ashkenazi IBD, `ROQ7`/`I14852` inside- vs. outside-`IBD1` overlap, and `Behar 2013` `f_3`/`f_4`.
  - [`stage3_dates_admixture_and_ibd_timing.py`](stage3_dates_admixture_and_ibd_timing.py) — Clean Norwich `ADMIXTOOLS` `qpWave`/`qpAdm`, Moorjani Lab `DATES v4010` admixture timing, and `6 × 6` `ancIBD` coalescence demography.
  - [`stage4_triangulation_and_ydna_e2.py`](stage4_triangulation_and_ydna_e2.py) — 3-way `ROQ7 × I14852` parental haplotype triangulation and `ROQ7` Y-DNA `E2` marker audit.
  - [`make_figures.py`](make_figures.py) — Generates vector PDF and 300-DPI PNG Figures 1–3.
  - [`verify.py`](verify.py) — Standalone verification audit across all outputs, gates, provenance, and figures.
- **Provenance manifest:** [`outputs/inputs.tsv`](outputs/inputs.tsv) (ENA `PRJEB55223` run accessions, byte lengths, verified MD5 and SHA-256 digests).
