# Study 2: Living Diaspora Diploid IBD, Ashkenazi Cline Stratification, and Ancient European Admixture Localization

This study evaluates three pre-registered questions extending Study 1 ([`01_integrated_tsarfat_profile/`](../01_integrated_tsarfat_profile/README.md)) across strictly public datasets recorded with SHA-256 checksums in [`outputs/inputs.tsv`](outputs/inputs.tsv):

1. **Module 2A (`Behar et al. 2013` `khazar3`):** LD-pruned diploid Cotterman IBD (`>= 8 cM` primary, `>= 6 cM` secondary) between all `31` primary `te32` imputed medieval Jewish genomes and `146` living Jewish individuals (`13` regional panels) plus `179` non-Jewish European, Levantine, and North African negative controls (`94,891` independent markers).
2. **Module 2B (`Gladstein–Hammer` `AJ272` + `GEO` `GSE23636`):** Out-of-sample three-way Slavic-vs.-Mediterranean ancestry stratification, odd-vs.-even split-chromosome reproducibility, and cross-chromosome diploid IBD association across `743` unrelated living Ashkenazi Jewish controls (`272` Gladstein–Hammer + `471` `Bray et al. 2010` Affymetrix 6.0 controls, zero cross-cohort duplicates or relatives).
3. **Module 2C (`AADR v66.p1` `2M`):** Technology-matched capture (`.AG`) and shotgun (`.SG`) ancient European regional localization across `455` extracted public genomes (`1,145,078` SNPs; `209,767` transversions) via unconfounded cross-sphere `f4` statistics and `627` official `ADMIXTOOLS 8.0.2` competitive rotating `qpAdm` runs (including an explicit `30`-model `inbreed: YES` vs. `inbreed: NO` sensitivity audit).

Pre-registered hypotheses, validation gates, and identifiability bounds appear in [`DESIGN.md`](DESIGN.md).

---

## Executive Synthesis

1. **Regional Diaspora Haplotype Survival & French-to-Maghrebi Signal (Module 2A):** With empirical-Bayes target-matched allele frequencies holding non-Jewish false-positive rates near zero (`0.074 cM/pair` European, `0.038 cM/pair` Levantine, `0.000 cM/pair` North African at `>= 8 cM`), living **`France_Jew` (`n = 6`)** peaks across the entire `khazar3` panel for both Rhineland **`Ashkenaz_ErfME` (`18.78 cM/pair`)** and medieval ***Tsarfat* (`Tsarfat_5` `4.77 cM/pair`; `Tsarfat_4_ROQ` `3.39 cM/pair`)**, alongside low `Knaan_ErfEU` (`1.82 cM/pair`; `Ashk/Knaan = 10.3×` vs. `5.7×` in `Western_Ashkenazi` and `2.9×` in `Eastern_Ashkenazi`). Outside Ashkenazim, direct `8–31 cM` tracts survive selectively in **`Italy_Jew`** (`I14852 × ItalyJew3` `31.19 cM` on `chr20`, plus independent `I14852` `12.86 cM` and `ROQ4` `9.91 cM` sharing at the exact same `chr11: 101–114 cM` locus), **`Turkish_Sephardic`** (`Tsarfat_4_ROQ` `1.82` and `Sepharad_TarIbe` `1.47` exceeding `Ashkenaz_ErfME` `1.36 cM/pair`), **`Morocco_Jew`** (`Tsarfat_4_ROQ` `1.20 cM/pair` and `Sepharad_TarIbe` `0.62 cM/pair`—`24×` and `12×` above `Ashkenaz_ErfME` `0.05 cM/pair`, across `6/15` Moroccan Jews vs. `0.000 cM/pair` in `CTRL_Moroccans`), and **`Maghreb_Other_Jew`** (`16.4 cM` `ROQ3 × AlgeriaJew5183`, `16.3 cM` `ROQ5 × AlgeriaJew4787`, `14.4 cM` `ROQ4 × LibyaJew1605`). `Yemen_Jew` (`n = 15`) sits at `0.0000 cM/pair` across all four medieval European spheres.
2. **Modern Ashkenazi Western Cline Reflects Rhineland *Ashkenaz* vs. *Knaan*, Replicating Across `736` Core Controls (Module 2B):** Gate 2B-4 verifies zero overlap between `AJ272` and `GSE23636` (`AF r = 0.99701`, max cross-cohort kinship `0.0238`), tripling the unrelated modern Ashkenazi IBD benchmark (`736` ancestry-core controls) and replicating the exact four-sphere hierarchy (`Ashkenaz_ErfME` `14.41 / 12.01` >> `Knaan_ErfEU` `4.59 / 4.23` > `Tsarfat_5` `2.91 / 2.64` > `Tsarfat_4_ROQ` `2.18 / 2.02` >> `Sepharad_TarIbe` `0.71 / 0.58 cM/AJ`). Gate 2B-2 exposes a crucial compositional contrast: outlier-filtered `AJ272_core` (`n = 269`, removing one mislabeled `93%`-Slavic individual, one `40%`-Slavic admixed individual, and one `1.3%`-Slavic Western outlier) retains reproducible genome-wide Western-vs.-Eastern cline structure (`odd/even r = 0.151`, `p = 0.0131`), whereas `GSE23636_core` (`n = 467`, mean Slavic `+1.31%` higher) is genetically homogeneous (`odd/even r = -0.004`, `p = 0.925`). Inside `AJ272_core`, cross-chromosome IBD regression supports a significant Western shift for Rhineland `Ashkenaz_ErfME` (`r_xchr = -0.102`, `p = 0.020` at `>= 8 cM`; `r_xchr = -0.141`, `p = 0.0019` at `>= 6 cM`) and `Ashkenaz − Knaan` (`r_xchr = -0.114`, `p = 0.0093` at `>= 8 cM`; `p = 0.0012` at `>= 6 cM`), climbing from `13.82 cM` in the Easternmost quintile to `16.35 cM` in the Westernmost quintile and `16.85 cM` in the Westernmost decile (`alpha_slav = 8.0%`). Medieval *Tsarfat* remains essentially flat across the cline (`r_xchr = -0.047` to `-0.062`, `p = 0.15–0.28`; Westernmost decile `2.80` vs. rest `2.92 cM`), consistent with *Tsarfat*'s modern Ashkenazi sharing deriving largely from pre-split Western Jewish founder haplotypes distributed uniformly across Ashkenazim.
3. **Ancient European Component of *Tsarfat* Localizes to Central/Northern Italy Rather Than Northern Gaul or Rhineland (Module 2C):** Under strict competitive rotating `ADMIXTOOLS 8.0.2` `qpAdm` (`all` SNPs, competing regional European proxies placed in `Right`; `30/30` `p >= 0.05` agreement and median `|\Delta w| = 0.0000` between `inbreed: YES` and `inbreed: NO` on `R12_multi`), every Northern and Northeastern European proxy (`Belgium_Medieval_AG`, `Germany_Rhineland_AltInden_AG`, `Germany_Saxon_AG`, `France_GrandEst_IA2_AG`, `France_GrandEst_LA_SG`, `Belgium_HighMed_SG`, `England_Saxon_SG`, `Germany_Bavaria_EarlyMed_SG`) as well as Imperial Roman Sicily (`Italy_Sicily_ImpRom_AG`) is rejected (`p <= 0.0020`). The sole three feasible passing rotating models for `Tsarfat_4_ROQ` are all Central Italian (`Italy_Lazio_LA_SG` `p = 0.117`, capture-matched `Italy_Lazio_EarlyMed_AG` `p = 0.055`, `Italy_Lazio_Med_SG` `p = 0.051`), joined on `R16` baseline by `Italy_Tuscany_EarlyMed_AG` (`p = 0.282`), `Italy_Piedmont_Lomb2_AG` (`p = 0.156`), and `France_SouthEast_IA2_AG` (`p = 0.149`). Unconfounded cross-sphere `f4` statistics separate `Tsarfat` (`Z = -2.93` to `-3.48`) and `Ashkenaz_ErfME` (`Z = -2.41`, TV `-2.34`) toward `Italy_Lazio_LA_SG` while pulling Catalan `Sepharad_TarIbe` toward `Spain_LA_Christian_SG` and `Spain_Medieval_AG` (`#1` rotating fit for `Sepharad_TarIbe`, `p = 0.0492`), with flat symmetry (`|Z| <= 1.22` all SNPs) between *Tsarfat* and `Ashkenaz_ErfME` across all Northern-vs.-Italian contrasts.

---

## 1. Module 2A: Regional Modern Jewish Diaspora Diploid IBD (`Behar et al. 2013` `khazar3`)

![Regional modern Jewish diaspora diploid IBD across medieval European Jewish spheres](figures/fig1_diaspora_diploid_ibd.png)

### 1.1 Validation Gates (`outputs/diaspora_ibd_qc_gates.tsv`)
- **Gate 2A-1 (Genetic map & LD pruning):** Interpolating `GRCh37` genetic positions (`cM`) from `ancibd_h5` onto `262,385` strand-reconciled `khazar3 ∩ ancibd_h5` SNPs and pruning via `plink --indep-pairwise 50 5 0.2` yielded **`94,891`** independent markers.
- **Gate 2A-2 (AF reconciliation & C/Python identity):** Genome-wide AF correlation between `all31` medieval imputed genomes and `khazar3` (`n = 325`) reached `r = 0.96864` (masking `5` extreme probe outliers `|diff| > 0.50`); the C forward–backward engine matched Python to `4.35 × 10^-16`.
- **Gate 2A-3 (Negative-control FPR calibration, `>= 8 cM`):** Empirical-Bayes target-matched AFs (`target_eb`, `alpha = 20` pseudo-counts toward pooled West Eurasian/Jewish AF) cut false-positive rates by `~35%` compared to pooled AFs:
  - `Control_Europe` (`3,131` pairs across French, North/Central Italian, South Italian/Sicilian, Spaniards, Lithuanian/Belorussian): **`0.0736 cM/pair`** (`24/3,131` pairs, `2 >= 12 cM`).
  - `Control_Levant` (`2,046` pairs across Lebanese, Syrians, and `42` bottlenecked Druze): **`0.0383 cM/pair`** (`8/2,046` pairs, `0 >= 12 cM`).
  - `Control_NorthAfrica` (`310` pairs across Moroccans): **`0.0000 cM/pair`** (`0/310`).
- **Internal biological positive controls:** In `Morocco_Jew_14`, the Erfurt mother–son parent–offspring pair `I13869.AG` and `I14904.AG` independently recovered the identical `8.9 cM` tract on `chr1: 126.7–135.8 cM` (`253` SNPs, `mean_post = 0.990–0.993`). In `ItalyJew3`, `I14852.AG.TW` (`12.86 cM`, `436` SNPs) and `ROQ4` (`9.91 cM`, `370` SNPs) independently shared the same `chr11: 101.1–114.7 cM` *Tsarfat* haplotype.

### 1.2 Four-Sphere Regional Diaspora Sharing (`outputs/diaspora_ibd_sphere_summary.tsv`, `target_eb`, `>= 8 cM`)

| Living Target Panel (`n`) | `Ashkenaz_ErfME` (`cM/pair`) | `Knaan_ErfEU` (`cM/pair`) | `Tsarfat_4_ROQ` (`cM/pair`) | `Tsarfat_5` (`cM/pair`) | `Sepharad_TarIbe` (`cM/pair`) | `Ashk / Knaan` Ratio |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`France_Jew`** (`6`) | **`18.78`** | `1.82` | **`3.39`** | **`4.77`** | `0.75` | **`10.3×`** |
| **`Western_Ashkenazi`** (`9`) | **`13.60`** | `2.40` | `1.44` | `2.94` | `1.14` | **`5.7×`** |
| **`Eastern_Ashkenazi`** (`9`) | `11.07` | **`3.87`** | `2.46` | `2.63` | `0.34` | **`2.9×`** |
| `Romanian_Jew` (`3`) | `10.64` | `3.66` | `0.95` | `0.76` | `0.00` | `2.9×` |
| **`Italy_Jew`** (`10`) | **`4.65`** | `1.27` | `1.25` | **`2.24`** | **`2.22`** | — |
| `Balkan_Sephardic` (`9`) | `4.44` | `2.85` | `0.80` | `0.82` | `1.69` | — |
| **`Turkish_Sephardic`** (`10`) | `1.36` | `0.58` | **`1.82`** | `1.46` | **`1.47`** | — |
| **`Morocco_Jew`** (`15`) | **`0.05`** | `0.16` | **`1.20`** | **`1.09`** | **`0.62`** | — |
| **`Maghreb_Other_Jew`** (`17`)* | `0.98` | `0.33` | `0.94` | `0.88` | `0.86` | — |
| `Iraq` / `Iran_Kurd` / `Cauc._CA_Syr.` (`45`) | `0.04–0.32` | `0.00–0.22` | `0.00–0.31` | `0.00–0.25` | `0.00` | — |
| `Yemen_Jew` (`15`) | `0.00` | `0.00` | `0.00` | `0.00` | `0.00` | — |
| Non-Jewish Controls (`179`) | `0.00–0.16` | `0.00–0.09` | `0.00–0.31` | `0.00–0.24` | `0.00–0.25` | — |

*\*Individual audit notes (`outputs/diaspora_ibd_top_tracts.tsv`):*
- **`France_Jew`:** Uniform across all `6 / 6` individuals (`148.2–313.7 cM` total with `Ashkenaz_ErfME`, `4 / 6` with `Tsarfat` up to `61.6 cM`).
- **`Italy_Jew`:** `9 / 10` share `>= 8 cM` with `Ashkenaz_ErfME` (`8.5–130.5 cM`) and `4 / 10` with `Tsarfat`, led by `ItalyJew3` (`31.19 cM` on `chr20` with `I14852.AG.TW`, `795` SNPs, `mean_post = 0.9955`; `18.39 cM` with `ROQ13`; `13.97 cM` with `ROQ4`; `12.86 cM` with `I14852`), reflecting documented late-medieval Franco-German Jewish migration into northern Italy alongside older Italki–Sephardic links.
- **`Balkan_Sephardic` vs. `Turkish_Sephardic`:** `8 / 9` Bulgarian Sephardic individuals carry substantial `Ashkenaz_ErfME` (`12.3–111.2 cM`) and `Knaan_ErfEU` (`11.1–75.8 cM`) sharing (aligning with pre-1492 Hungarian/Bavarian Ashkenazi lineages integrated into Bulgarian Jewry), whereas all `10 / 10` `Turkish_Sephardic` individuals show lower Ashkenazi/Knaan sharing with `Tsarfat_4_ROQ` (`1.82 cM/pair`, including `16.16 cM` `ROQ1 × sephardic8tur`) and `Sepharad_TarIbe` (`1.47 cM/pair`, including `12.84 cM` `ROQ2 × sephardic5tur`) exceeding `Ashkenaz_ErfME`.
- **`Morocco_Jew` & `Maghreb_Other_Jew`:** Six of `15` Moroccan Jews carry `8.4–12.2 cM` high-posterior *Tsarfat* tracts (led by high-coverage `ROQ5` with `5` tracts plus `ROQ4`, `ROQ7`, and `I14852`) and `3 / 15` carry `Sepharad_TarIbe` tracts (`ROQ2, ROQ3, ROQ13`), versus `1 / 15` (`9.0 cM`) for `Ashkenaz_ErfME`—consistent with Catalan/French-refugee descendants dispersing to North Africa after 1391/1492. In `Maghreb_Other_Jew`, `TunisiaJew6074` is an explicit Ashkenazi-admixed outlier (`100.2 cM` `Ashkenaz_ErfME`, `47.3 cM` `Knaan`), while `AlgeriaJew5183`, `AlgeriaJew4787`, `AlgeriaJew5216`, and `LibyaJew1605` carry `11.2–16.4 cM` *Tsarfat* and *Sepharad* tracts.

---

## 2. Module 2B: Western-vs.-Eastern Ashkenazi Cline IBD (`AJ272` + `GSE23636`)

![Empirical Western-vs-Eastern Ashkenazi cline stratification and cross-chromosome IBD correlation](figures/fig2_ashkenazi_cline_and_replication.png)

### 2.1 Deduplication, Calibration, and Split-Chromosome Gates (`outputs/ashkenazi_cline_qc_gates.tsv`)
- **Gate 2B-1 (Out-of-sample 3-way calibration on `khazar3`):** Finite-sample bias-corrected 3-way projection (`Slavic_Baltic`, `South_Med_EUR`, `Levant` from non-Jewish `khazar3` references only) recovers published Slavic fractions cleanly on labeled `khazar3` Jews ([`outputs/ashkenazi_cline_khazar3_calibration.tsv`](outputs/ashkenazi_cline_khazar3_calibration.tsv)): `Turkish_Sephardic` `1.96%`, `Italy_Jew` `2.07%`, `France_Jew` `6.67%`, `Western_Ashkenazi` `14.90%`, `Eastern_Ashkenazi` `17.76%`.
- **Gate 2B-4 (`GSE23636` hg18 liftover & zero-overlap deduplication):** Exact `(chrom, rsID)` mapping places `189,931` `GSE23636` SNPs onto `GRCh37` (`62,460` unambiguous overlap with `AJ272`, `AF r = 0.99701`; `73,685` LD-pruned SNPs overlapping `ancibd_h5`). All-pairs GRM kinship across `54,042` `MAF >= 0.05` SNPs finds **`0` duplicates, `0` 1st/2nd-degree, and `0` 3rd-degree relatives** between `AJ272` and `GSE23636` (`max phi = 0.0238`) or within either cohort, retaining **`743` independent controls** (`736` after filtering `3/272` and `4/471` `> 3.5 MAD` ancestry outliers—notably catching a mislabeled `92.9%`-Slavic non-Jewish individual `AJ272_241` with `0.00 cM` `Ashkenaz_ErfME` and a `39.9%`-Slavic admixed individual `AJ272_146`, alongside an un-Slavicized `1.3%`-Slavic Western Jew `AJ272_268` carrying `24.04 cM` `Ashkenaz_ErfME`).
- **Gate 2B-2 (Cohort compositional contrast):**
  - **`AJ272_core` (`n = 269`):** `alpha_slav = 15.53% ± 4.15%`, passing odd-vs.-even split-chromosome reproducibility (**`r = 0.151`, `p = 0.0131`**; `r = 0.529` including the `3` outliers).
  - **`GSE23636_unrel_core` (`n = 467`):** Shifted `+1.31%` higher Slavic (`16.84% ± 4.31%`) and genetically homogeneous (**`odd/even r = -0.0044`, `p = 0.925`**), demonstrating why cross-chromosome scoring is essential to prevent same-chromosome local-tract circularity (`GSE23636` `DIFF_Ashk_minus_Knaan` `r_full = -0.143` collapses to `r_xchr = -0.030`, `p = 0.354`).

### 2.2 Cross-Chromosome Cline Associations & Two-Cohort Replication (`outputs/ashkenazi_cline_ibd_associations.tsv`)

| Cohort / Metric | Mean `>= 8 cM` (`AJ272` / `GSE23636`) | `AJ272_core` `r_xchr` (`>= 8 cM`, `p_perm`) | `AJ272_core` `r_xchr` (`>= 6 cM`, `p_perm`) | `AJ272_core` West vs. East Tertile (`>= 8 cM`, `p_perm`) | `AJ272_core` West Decile (`p10`) vs. Rest (`>= 8 cM`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`DIFF: Ashkenaz − Knaan`** *(pos. ctrl)* | `+9.82 / +7.78` | **`-0.1144` (`p = 0.0093`)** | **`-0.1494` (`p = 0.0012`)** | **`11.06` vs. `9.20`** (`p = 0.0266`) | `12.56` vs. `9.52` |
| **`Ashkenaz_ErfME`** | `14.41 / 12.01` | **`-0.1015` (`p = 0.0204`)** | **`-0.1406` (`p = 0.0019`)** | `15.34` vs. `14.00` (`p = 0.0734`) | **`16.85`** vs. `14.14` |
| `Knaan_ErfEU` | `4.59 / 4.23` | `+0.0446` (`p = 0.310`) | `+0.0506` (`p = 0.249`) | `4.28` vs. `4.81` (`p = 0.135`) | `4.29` vs. `4.62` |
| **`Tsarfat_5`** | `2.91 / 2.64` | `-0.0465` (`p = 0.284`) | `-0.0539` (`p = 0.212`) | `3.01` vs. `2.89` (`p = 0.770`) | `2.80` vs. `2.92` |
| **`Tsarfat_4_ROQ`** | `2.18 / 2.02` | `-0.0621` (`p = 0.155`) | `-0.0619` (`p = 0.156`) | `2.12` vs. `1.95` (`p = 0.649`) | `1.62` vs. `2.24` |
| `Sepharad_TarIbe` | `0.71 / 0.58` | `-0.0450` (`p = 0.307`) | `-0.0729` (`p = 0.087`) | `0.58` vs. `0.70` (`p = 0.624`) | `0.64` vs. `0.72` |

Both independent modern cohorts replicate the four-sphere sharing hierarchy across `736` unrelated living Ashkenazim, with `GSE23636`'s higher Slavic mean paired with a lower `Ashkenaz / Knaan` ratio (`2.84×` vs. `3.14×` in `AJ272`). Inside `AJ272_core`, the empirical Western-vs.-Eastern cline is driven strongly by Rhineland `Ashkenaz_ErfME` (rising smoothly into the `alpha_slav = 8.0%` Westernmost decile at `16.85 cM`, bridging directly toward `France_Jew` at `18.78 cM`), while medieval *Tsarfat* remains flat across all quintiles (`2.46–3.31 cM`), aligning with Study 1's two-stage bottleneck model in which *Tsarfat* contributes older pre-split founder haplotypes spread evenly across modern Ashkenazim whereas the post-bottleneck Western Ashkenazi core descends primarily from Rhineland `Ashkenaz_ErfME`.

---

## 3. Module 2C: Technology-Matched Ancient European Source Localization (`AADR v66.p1`)

![Technology-matched ancient European admixture localization in medieval Tsarfat, Ashkenaz, and Sepharad](figures/fig3_european_source_localization.png)

### 3.1 Reference Inventory & Validation Gates (`outputs/aadr_europe_source_roster.tsv`, `outputs/europe_source_tech_symmetry_gate.tsv`, `outputs/europe_source_inbreed_sensitivity.tsv`)
- **AADR v66.p1 French availability bound:** Zero Late Antique or Medieval genomes exist in `AADR v66.p1` from Normandy or Provence (`n = 0`) and only `n = 1` from northern France proper (`Oise`). Northern/Northeastern Gallic localization therefore uses capture-matched `Belgium_Medieval_AG` (`n = 20`), `Germany_Rhineland_AltInden_AG` (`n = 10`, `~600 CE`), and `France_GrandEst_IA2_AG` (`n = 11`), paired with shotgun `France_GrandEst_LA_SG` (`n = 8`, `~370 CE`) and `Belgium_HighMed_SG` (`n = 20`).
- **Gate 2C-2 (Extraction fidelity):** `1.000000` exact allele identity on `I14852.AG.TW` (`699,050` SNPs), `I13867.AG` (`716,953` SNPs), and `SB605.SG` (`985,195` SNPs).
- **Gate 2C-1 (`.AG` vs. `.SG` technology symmetry):** `Belgium_Medieval_AG` vs. `Belgium_HighMed_SG` is symmetric across all targets (`|Z| <= 0.87` for `Tsarfat`, `Ashkenaz`, `Knaan`, `Norwich` TV; `Sepharad` `+2.02` all / `+1.54` TV); `England_Saxon_AG` vs. `England_Saxon_SG` shows all-SNP transition-linked asymmetry in `Ashkenaz_ErfME` (`Z = -4.19` -> `-1.53` TV) and `Lebanon_Roman` (`Z = -2.19` -> `-0.42` TV), validating strict separation of `.AG` and `.SG` grids plus transversion replication.
- **`inbreed: YES` vs. `inbreed: NO` sensitivity (`R12_multi`, `n = 30` rotating `.AG` models):** Because `R16_deep` contains four `n = 1` ancient outgroups (`Russia_UstIshim`, `Russia_Kostenki`, `Ethiopia_Mota`, `Luxembourg_Loschbour`), `ADMIXTOOLS 8.0.2` `qpfstats` requires `inbreed: NO` (`inbreed: YES` aborts with `fatalx: pop: Russia_UstIshim has sample size 1 and inbreed set`). Re-running all `30` rotating `.AG` models on the `12` multi-sample outgroups (`R12_multi`) under both settings shows near-exact equivalence: `r = 0.99999`, median `|\Delta w_{\mathrm{euro}}| = 0.0000`, max `0.0110`, and **`30 / 30` (`100%`) agreement on `p >= 0.05`**.

### 3.2 Competitive Rotating `qpAdm` & Unconfounded Cross-Sphere `f4` (`outputs/europe_source_rotating_qpadm.tsv`, `outputs/europe_source_cross_sphere_f4.tsv`)

Placing competing regional European proxies directly into `Right` (`Lebanon_Roman + Euro_i + Canary_Guanche`, all SNPs; `R16` baseline shown in parentheses for `.AG` grid) sharply separates the North-vs.-South European cline:

| European Regional Proxy (North → South) | Grid | `Tsarfat_4_ROQ` `p` (`R16` base) | `Tsarfat_4_I14852` `p` | `Ashkenaz_ErfME` `p` (`R16` base) | `Sepharad_TarIbe` `p` (`R16` base) | `Tsarfat_4_ROQ` Weights (`Lev / Euro / Gua`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `Germany_Saxon_AG` | `.AG` | `0.0001` (`0.010`) | `<0.0001` | `<0.0001` (`0.0002`) | `<0.0001` (`0.002`) | `64.6 / 26.8 / 8.7%` |
| `Germany_Rhineland_AltInden_AG` | `.AG` | `0.0004` (`0.023`) | `0.0001` | `<0.0001` (`0.001`) | `0.0001` (`0.005`) | `64.6 / 26.5 / 8.9%` |
| `Belgium_Medieval_AG` | `.AG` | `0.0010` (`0.021`) | `0.0001` | `<0.0001` (`0.002`) | `0.0005` (`0.011`) | `64.3 / 27.1 / 8.6%` |
| `France_GrandEst_IA2_AG` | `.AG` | `0.0004` (`0.042`) | `<0.0001` | `<0.0001` (`0.014`) | `0.0004` (`0.025`) | `62.2 / 29.0 / 8.8%` |
| `France_GrandEst_LA_SG` | `.SG` | `0.0020` | `0.0001` | `<0.0001` | `0.0001` | `64.0 / 26.8 / 9.2%` |
| `Spain_Catalonia_LA_AG` | `.AG` | `0.0004` (`0.053`) | `0.0001` | `<0.0001` (`0.019`) | `0.0004` (`0.043`) | `57.9 / 33.4 / 8.8%` |
| **`Spain_Medieval_AG`** | `.AG` | `0.0113` | `0.0017` | `0.0075` | **`0.0492`** | `55.1 / 37.3 / 7.6%` |
| `France_SouthEast_IA2_AG` | `.AG` | `0.0123` (`0.149`) | `0.0005` | `0.0003` (`0.021`) | `0.0155` (`0.257`) | `59.3 / 31.0 / 9.7%` |
| `Italy_Piedmont_Lomb2_AG` | `.AG` | `0.0023` (`0.156`) | `0.0002` | `0.0002` (`0.082`) | `0.0025` (`0.110`) | `54.8 / 36.1 / 9.1%` |
| `Italy_Tuscany_EarlyMed_AG` | `.AG` | `0.0073` (`0.282`) | `0.0006` | `0.0001` (`0.030`) | `0.0003` (`0.007`) | `36.3 / 53.5 / 10.2%` |
| **`Italy_Lazio_EarlyMed_AG`** | `.AG` | **`0.0546`** | **`0.0085`** | `0.0039` | `0.0019` | **`37.3 / 53.0 / 9.8%`** |
| **`Italy_Lazio_Med_SG`** | `.SG` | **`0.0510`** | `0.0019` | `<0.0001` | `0.0010` | **`30.1 / 58.4 / 11.5%`** |
| **`Italy_Lazio_LA_SG`** | `.SG` | **`0.1169`** | **`0.0081`** | `0.0001` | `0.0001` | **`14.2 / 73.2 / 12.7%`** |
| `Italy_Basilicata_LA_AG` | `.AG` | `0.0004` (`0.054`) | `<0.0001` | `<0.0001` (`0.005`) | `0.0001` (`0.017`) | `28.9 / 60.4 / 10.7%` |
| `Italy_Sicily_ImpRom_AG` | `.AG` | `<0.0001` (`0.004`) | `<0.0001` | `<0.0001` (`<0.0001`) | `<0.0001` (`<0.0001`) | *(infeasible: Lev < 0)* |

Key localization inferences and identifiability bounds:
- **Central/Northern Italian localization over Northern Gaul and Sicily:** Every Northern/Northeastern European proxy (`Germany_Saxon`, `Rhineland_AltInden`, `Belgium_Medieval`, `France_GrandEst_IA2/LA`, `England_Saxon`, `Bavaria`) and Imperial Roman Sicily fail rotating `qpAdm` (`p <= 0.0020`). Only Central Italian proxies (`Italy_Lazio_EarlyMed_AG`, `Italy_Lazio_LA_SG`, `Italy_Lazio_Med_SG`) pass strict rotating `qpAdm` on `Tsarfat_4_ROQ` (`p = 0.051–0.117`), while `Italy_Tuscany_EarlyMed_AG` (`p = 0.282`), `Italy_Piedmont_Lomb2_AG` (`p = 0.156`), and `France_SouthEast_IA2_AG` (`p = 0.149`) lead on `R16`.
- **Cross-sphere differentiation of *Sepharad* vs. *Tsarfat* / *Ashkenaz*:** Canceling the shared Levantine Jewish base via `f4(Sphere_1, Sphere_2; Euro_C, Euro_D)` separates `Tsarfat_4_I14852` (`Z = -3.48` all, `-2.21` TV), `Tsarfat_4_ROQ` (`Z = -2.93` all), and `Ashkenaz_ErfME` (`Z = -2.41` all, `-2.34` TV) toward `Italy_Lazio_LA_SG` while pulling Catalan `Sepharad_TarIbe` toward `Spain_LA_Christian_SG` (matching `Sepharad_TarIbe`'s `#1` rotating `qpAdm` fit with `Spain_Medieval_AG`, `p = 0.0492`). Between `Tsarfat` and `Ashkenaz_ErfME`, every Northern-vs.-Italian cross-sphere contrast stays within `|Z| <= 1.22` on all SNPs (`Belgium_Medieval_AG` vs. `Tuscany` `Z = +0.83`; `Rhineland_AltInden` vs. `Tuscany` `Z = +1.10`; `GrandEst_LA` vs. `Lazio_LA` `Z = -1.22`), showing zero excess Northern Gallic or Rhineland gene flow distinguishing *Tsarfat* from `Ashkenaz_ErfME`.
- **Transversion & 4-way identifiability bounds:** On transversions (`209,767` SNPs), SEs roughly double and multiple neighboring Western/Mediterranean European proxies pass simultaneously for `Tsarfat_4_ROQ` (`p = 0.10–0.45`, while `Italy_Sicily_ImpRom_AG` remains rejected at `p = 0.0005`). Four-way two-wave European mixture models (`Italian + Northern European`) suffer severe collinearity (`SE = 0.7–300+`), leaving minor secondary Northern European gene flow (`~0–10%`) below `qpAdm` resolution at `n = 4–12`.

---

## Reproducibility and Tracked Artifacts

- **Scripts:**
  - [`stage1_diaspora_ibd_khazar3.py`](stage1_diaspora_ibd_khazar3.py) — Module 2A LD-pruned Cotterman diploid IBD across `khazar3` (`target_eb` & `pooled` AF, negative-control FPR gates).
  - [`stage2_ashkenazi_cline_ibd.py`](stage2_ashkenazi_cline_ibd.py) — Module 2B `AJ272` + `GSE23636` hg18 remapping, GRM deduplication, 3-way split-chromosome ancestry scoring, and cross-chromosome IBD permutation tests.
  - [`stage3a_extract_aadr_europe.py`](stage3a_extract_aadr_europe.py), [`stage3b_european_source_localization.py`](stage3b_european_source_localization.py), [`stage3c_finish_qpadm_and_inbreed_audit.py`](stage3c_finish_qpadm_and_inbreed_audit.py) — Module 2C `AADR v66.p1` streaming extraction, `.AG`/`.SG` symmetry gate, cross-sphere `f4`, split full-rank `qpfstats`, `627` rotating `ADMIXTOOLS 8.0.2` `qpAdm` models, and `inbreed: YES` sensitivity audit.
  - [`make_figures.py`](make_figures.py) — Generates all three vector PDF + 300-DPI PNG figures in [`figures/`](figures/).
  - [`verify.py`](verify.py) — Standalone verification suite (`6` checks: outputs/figures, SHA-256 manifest, Modules 2A–2C numerical gates, public-data boundary, and prose calibration).
- **Compact Results:** All `14` TSV tables reside in [`outputs/`](outputs/), anchored by [`outputs/inputs.tsv`](outputs/inputs.tsv).
