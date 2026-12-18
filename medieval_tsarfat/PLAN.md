# Master Plan — Medieval *Tsarfat* Jewish Population Genetics Track

## 1. Core Scientific Framing

Medieval European Jewish communities organized culturally and geographically across four recognized spheres:
- ***Tsarfat*** (Northern France and Anglo-Norman England, `11th–14th` c.) — proxy cohort: `Norwich_1190` (`SB605/606/671` representative `SB605.SG`, `SB676.SG`, `SB696.SG`), `Tarrega_West` (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`), and `Erfurt_I14852` (`I14852.AG.TW` / `I14852.AG`).
- ***Ashkenaz*** (Rhineland and Thuringia, *bney hes*) — proxy cohort: `Erfurt_ME_core` (`12` diploid-imputed burials excluding `I14852`).
- ***Knaan*** (Bohemia, Moravia, Silesia, *bney khes*) — proxy cohort: `Erfurt_EU` (`11` diploid-imputed burials carrying Slavic + early-medieval East Asian ancestry).
- ***Sepharad* / Catalonia** (Iberian Jewish core) — proxy cohort: `Tarrega_Iberian` (`ROQ2`, `ROQ3`, `ROQ13`).

## 2. Strictly Public Data Boundary & Zero-Download Policy

- Strictly public datasets only (`PRJEB107193`, `PRJEB53475`, `PRJEB55223`, `AADR v66.p1`, `Behar 2013` `khazar3`, `Gladstein–Hammer` `272` Ashkenazi controls, `1000G Phase 3`).
- Zero new heavy network downloads: all analyses run on already-imputed `geekom` diploid BCFs (`te32.chr{1..22,X}.bcf`), already-extracted public `.npz` arrays, `Behar 2013` PLINK binaries (`khazar3`), `hapROH` 1000G reference panel, and verified Study 5 Norwich `ancIBD`/`qpWave`/`qpAdm` outputs.

## 3. Pre-Registered Track Questions & Hypotheses

1. **Internal *Tsarfat* Homogeneity:** Are `ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`, `I14852`, and clean `Norwich_1190` mutually cladal (`qpWave` rank `0`) on deep ancestry alongside a wider effective population size (`hapROH` `N_e ~ 2,000–3,000`) than Rhineland `Erfurt_ME_core` (`N_e ~ 950`)?
2. **Legacy in Living Jewish Populations (`Behar 2013`):** When living Western Ashkenazi, Eastern Ashkenazi, French, Italian, Turkish/Bulgarian Sephardic, and Moroccan Jews are modeled jointly against *Tsarfat*, *Ashkenaz* (`Erfurt_ME_core`), *Knaan* (`Erfurt_EU`), and *Sepharad* (`Tarrega_Iberian`), do modern French and Western Ashkenazi Jews derive substantial ancestry from *Tsarfat* alongside *Ashkenaz* and *Knaan*, and do modern Sephardic Jews separate from *Tsarfat* toward `Tarrega_Iberian`?
3. **Timing and Geography of the Ashkenazi Founder-Drift Signature:** Measuring `> 1,000` independent alleles strongly shifted in living Ashkenazim (`AJ272`) relative to Mediterranean Europeans (ascertained strictly outside medieval samples), is the Ashkenazi founder-drift enrichment already present at high levels across *Tsarfat* (`Norwich_1190` + `ROQ1, 4, 5, 7, I14852`), or did `Erfurt_ME_core` experience stronger secondary local drift (`N_e = 951`)?
4. **Sex-Biased Ancestry (`chrX` vs. Autosome) & Maternal-Lineage Differentiation:** Do *Tsarfat* and *Ashkenaz* share the same `chrX`-versus-autosome (`X/A`) European/Levantine balance and `X/A` drift ratio (`Q`), and does the dramatic `mtDNA K1a1b1a` enrichment of `Erfurt_ME_core` (`~60%`) distinguish Rhineland *Ashkenaz* from *Tsarfat* (`ROQ1, 4, 5, 7, I14852` + `Norwich_1190`)?

## 4. Identifiability Bounds

- **Peripheral-proxy limitation:** Because zero skeletons come from medieval France itself, every *Tsarfat* inference rests on triangulation across 1190 CE Norwich, 1348 CE Tàrrega's western stratum, and Erfurt's `I14852`; regional sub-structure inside northern France (e.g., Normandy vs. Champagne vs. Île-de-France) remains unresolved.
- **Kinship-pruning discipline:** `ROQ7` and `I14852` are 2nd/3rd-degree paternal kin (`1,183 cM`); all allele-frequency, `F_ST`, `qpAdm`, and `hapROH` summaries report both kinship-pruned (`Tsarfat_4_ROQ` = `{ROQ1, ROQ4, ROQ5, ROQ7}` and `Tsarfat_4_I14852` = `{ROQ1, ROQ4, ROQ5, I14852}`) and full (`Tsarfat_5`) estimates.
- **1000G Phase 3 imputation bound on rare Ashkenazi Mendelian variants:** Because 1000G Phase 3 lacks Ashkenazi WGS haplotypes, Ashkenazi-private rare mutations (`INFO < 0.10`) cannot be imputed from `te32`; targeted screening is restricted strictly to `INFO >= 0.40` variants plus directly captured `1240k`/`2M` sites and published Norwich calls (`Brace et al. 2022`).
- **Norwich transition discipline:** All AADR `Norwich_1190` genotype comparisons use transversions (`is_tv`) strictly to exclude `ATLAS Q < 30` transition bias, complemented by Study 5 clean-masked diploid `ancIBD` and `qpWave`/`qpAdm`.
