# Medieval *Tsarfat* Jewish Population Genetics

Standalone public paleogenomics track reconstructing and characterizing medieval ***Tsarfat*** (northern-French and Anglo-Norman) Jewry from its dispersed archaeological edges, contrasted systematically against the remaining three documented spheres of medieval European Jewry: ***Ashkenaz*** (Rhineland and Thuringia), ***Knaan*** (Bohemia, Moravia, and Silesia), and ***Sepharad* / Provence** (Catalonia and Iberia).

## Scientific Motivation

Zero medieval Jewish cemeteries inside the Kingdom of France have been sequenced. Medieval Hebrew geographic taxonomy—*Tsarfat*, *Ashkenaz*, *Knaan*, and *Sepharad*—identifies northern France as the demographic and cultural bridge linking Anglo-Norman England (`1066–1290`), the Rhineland (`SHUM`), and Catalonia (`post-1306` exiles). Building on the kinship and stratification findings in [`../tarrega_erfurt_kinship/`](../tarrega_erfurt_kinship/README.md), this track integrates three geographically peripheral ancient Jewish proxies anchored to northern France:

1. **1190 CE Anglo-Norman Norwich (`PRJEB55223`, `n = 3` unrelated lineages):** Historically documented northern-French (*Rouen/Normandy*) settlers in England (`SB605/606/671` collapsed archive triplet, `SB676`, `SB696`).
2. **1348 CE Tàrrega western stratum (`PRJEB107193`, `n = 4`):** `ROQ1`, `ROQ4`, `ROQ5`, and `ROQ7`, all excavated from adjacent units (`UE 1210–1222`) of mass grave `FS 164` and sharing nearly fivefold higher diploid IBD with 1190 CE Norwich than with the local Catalan Jewish stratum (`Tarrega_Iberian`) buried in the same cemetery.
3. **14th-century Erfurt western outlier (`PRJEB53475`, `n = 1`):** `I14852` (Grave 41, female aged `60+`), paternal-line close relative (`1,183 cM`) of `ROQ7` sharing `58.01 cM` mean diploid IBD with 1190 CE Norwich—more than triple her sharing with Erfurt's local `Erfurt_ME_core` (`17.50 cM`).

All analyses treat this combined cohort as a **triangulated peripheral proxy for medieval *Tsarfat***, explicitly testing internal homogeneity across its three sites and enforcing kinship pruning (`ROQ7` / `I14852`) across allele-frequency, `qpAdm`, and demographic inference.

## Key Synthesis (Study 1)

- **Single *Tsarfat* Ancestry Clade:** All five 14th-century *Tsarfat* burials (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`, `I14852`) and transversion-clean 1190 CE `Norwich_1190` fit one deep ancestry stream (`ADMIXTOOLS 8.0.2` `qpWave` `6`-way rank `0` `p = 0.784`), sharing the Western Jewish classical Mediterranean base with `Ashkenaz_ErfME` and `Sepharad_TarIbe` (`Western3_spheres_joint` `p = 0.832`) and separating cleanly from Slavic/East-Asian-admixed `Knaan_ErfEU` (`p = 2.77 × 10^-22`).
- **Two-Stage Western Bottleneck Separating *Tsarfat* from Rhineland *Ashkenaz*:** Deep cladality between *Tsarfat* and `Ashkenaz_ErfME` (`qpWave p = 0.893`) pairs with substantial drift divergence ($F_{\mathrm{ST}} = 0.0064–0.0068$, $Z = 7.3–8.6$), wider `hapROH` effective population size including `ROQ1` (`Tsarfat_5` $N_e = 2,200$, `Tsarfat_4_ROQ` $2,348$ vs. `Ashkenaz_ErfME` $951$, non-overlapping 95% CIs), sharply lower Ashkenazi founder-drift capture (`45.8%–48.7%` vs. `111.4%` on `TSI+Med`, $Z = 6.95$; `21.7%` vs. `79.9%` on ancestry-matched `MedJew`, $Z = 2.92$), unbottlenecked non-PAR `chrX` diversity (`0.995–1.020` vs. `0.936` in `Ashkenaz_ErfME`, $Z = -2.99$, plus `Ashkenaz` vs. `Knaan` Keinan $Q = 0.485 \pm 0.112$), and complete absence of canonical Ashkenazi maternal founders (`0/9` Big-4 `mtDNA` in *Tsarfat* vs. `9/12` in `Ashkenaz_ErfME`, exact Fisher `p = 0.00112`; `K1a1b1a` `0/9` vs. `7/12`, `p = 0.00712`).

## Study Modules

1. **[`01_integrated_tsarfat_profile/`](01_integrated_tsarfat_profile/README.md)** *(complete, verified)* — Integrated *Tsarfat* homogeneity (`qpWave`), kinship-pruned $F_{\mathrm{ST}}$, `Behar 2013` modern Jewish 4-sphere $f_4$ and `qpAdm`, unbiased genome-wide Ashkenazi founder-drift enrichment (`TSI+Med` and pure `MedJew` baselines), `INFO >= 0.40` functional/lactase/pigmentation/plague/founder allele audit, `chr1–22` `272`-AJ IBD landscape, `1000G RAF`-matched non-PAR `chrX`/autosome audit, unified `hapROH` `MLE_ROH_Ne` (including `ROQ1`), and 4-sphere uniparental repertoire.
2. **`02_diaspora_ibd_and_european_source/`** *(planned; see [`PLAN.md`](PLAN.md#5-planned-next-module-study-2-02_diaspora_ibd_and_european_source))* — Regional modern Jewish diploid IBD (`Behar 2013` `GSE51601`), empirical Western-vs.-Eastern Ashkenazi cline IBD stratification (`272` Gladstein–Hammer controls + optional open `GEO` `GSE23636`), and ancient European admixture-source localization (`AADR v66.p1` medieval France, Italy, Catalonia, and Germany).

See [`PLAN.md`](PLAN.md) for pre-registered hypotheses, identifiability bounds, and validation gates.
