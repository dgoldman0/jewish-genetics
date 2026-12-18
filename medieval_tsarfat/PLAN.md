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

---

## 5. Planned Next Module: Study 2 (`02_diaspora_ibd_and_european_source/`)

Study 1 (`01_integrated_tsarfat_profile/`, complete and verified) established single-stream deep homogeneity across 1190 CE Norwich, `Tarrega_West`, and `I14852` (`qpWave` `p = 0.784`) paired with a sharp two-stage Western bottleneck separating wider-$N_e$ *Tsarfat* (`N_e = 2,200–2,348`, `0/9` canonical Ashkenazi Big-4 `mtDNA`, unbottlenecked non-PAR `chrX`, `45.8%–48.7%` founder-drift capture) from tightly drifted Rhineland *Ashkenaz* (`Erfurt_ME_core`, `N_e = 951`, `9/12` Big-4 `mtDNA`, depleted `chrX`, `111.4%` founder-drift capture). Study 2 addresses the two remaining tractable questions using the closest openly available proxy datasets (lightweight `geekom` compute, minutes total, zero heavy BAM downloads):

### Module 2A. Regional Modern Jewish Diaspora Diploid IBD (`Behar 2013` `GSE51601`, Already on Disk)
- **Question:** Do long diploid haplotypes (`>= 6 cM` and `>= 8 cM`) from medieval *Tsarfat* (`ROQ1`, `ROQ4`, `ROQ5`, `ROQ7`, `I14852`) and *Sepharad* (`ROQ2`, `ROQ3`, `ROQ13`) surface directly inside living non-Ashkenazi and regional Ashkenazi Jewish panels (`6` French, `9` Western Ashkenazi, `9` Eastern Ashkenazi, `10` Italian, `10` Turkish Sephardic, `9` Balkan Sephardic, `15` Moroccan, `17` other Maghrebi, `44` Mizrahi Jews)?
- **Method:** Exact 2-state diploid Cotterman HMM across all `31` primary `te32` imputed medieval genomes (`ancibd_h5/ch1..22.h5`, `GP >= 0.90`) against `Behar 2013` `khazar3` (`~130` living Jewish individuals + non-Jewish European/Levantine negative controls to calibrate empirical false-positive rates on `~155k` matched SNPs).
- **Identifiability bound:** Per-region sample sizes (`n = 6–19`) yield low power for subtle rate differences; absence of long segments in a small panel remains inconclusive, and genuine `>= 8–12 cM` tracts exceeding negative-control false-positive bounds provide direct haplotype evidence of diaspora survival.

### Module 2B. Empirically Stratified Modern Ashkenazi Western-vs.-Eastern Gradient (`272` Gladstein–Hammer Controls on Disk + Optional Open `GEO` `GSE23636`)
- **Question:** Across living Ashkenazi Jews stratified empirically along the low-Slavic (`Western`/Rhineland-leaning) to high-Slavic (`Eastern`/Knaan-leaning) genetic axis, does medieval *Tsarfat* share disproportionately more diploid IBD with the least-Slavic, Western-shifted tail relative to `Ashkenaz_ErfME` and `Knaan_ErfEU`?
- **Method:** Score each of the `272` already-on-disk Gladstein–Hammer controls (with optional expansion to open `GEO` `GSE23636`, `Bray et al. 2010`, `~471` Ashkenazi individuals, after upfront size/metadata verification) on an out-of-sample Slavic-vs.-Western axis (`f4(Yoruba, AJ_i; Italian/Sardinian, Lithuanian/Belorussian)` or `1000G`/ancient PCA projection, strictly independent of all medieval Jewish genomes to avoid circularity). Test correlation and top-vs.-bottom tertile differences in `>= 6 cM` / `>= 8 cM` diploid IBD from `Tsarfat_4_ROQ`, `Tsarfat_5`, `Ashkenaz_ErfME`, `Knaan_ErfEU`, and `Sepharad_TarIbe` with block-bootstrap or permutation SEs.
- **Identifiability bound:** Empirical stratification resolves Western-vs.-Eastern genetic cline preference inside modern Ashkenazim without recovering historical town-level ancestry (Alsace vs. Franconia vs. Bohemia).

### Module 2C. Fine-Scale European Admixture Source Localization in Medieval *Tsarfat* (`AADR v66.p1`, Already on Disk)
- **Question:** Does the non-Levantine European ancestry component of medieval *Tsarfat* (`Norwich_1190` TV, `Tsarfat_4_ROQ`, `Tsarfat_4_I14852`) align closer to Late Antique/Early Medieval northern France and Normandy, southern France/Provence, Catalonia/Iberia, or northern/central Italy compared with `Ashkenaz_ErfME` and `Sepharad_TarIbe`?
- **Method:** Extract strictly public Late Antique and Early Medieval Western European (`France`, `England`, `Italy`, `Spain/Catalonia`, `Germany`) and ancient Levantine (`Lebanon_Roman`, `Levant_LBA/IA`) reference cohorts from the already-on-disk `AADR v66.p1` `2M` archive on `geekom` (`all` SNPs + `transversions`), running symmetric `f4(Outgroup, Medieval_Jewish_Sphere; Ancient_Euro_A, Ancient_Euro_B)` contrasts and competitive `ADMIXTOOLS 8.0.2` rotating `qpAdm` models (`inbreed: YES`).
- **Identifiability bound:** Ancient Western European regional groups (`Northern France`, `Northern Italy`, `Iberia`) exhibit modest mutual drift ($F_{\mathrm{ST}} \approx 0.002–0.005$); report exact `f4` $Z$-scores and all passing competitive `qpAdm` models (`p >= 0.05`) alongside confidence intervals on admixture proportions.

### Compute & Storage Budget (Study 2)
- **On-disk core (`2A`, `2B` on `AJ272`, `2C`):** Zero downloads (`0 B`), `< 2 GB` temporary workspace on `geekom`, `< 15 minutes` total wall-clock at `nice -n 15` (`<= 14` threads).
- **Optional `GSE23636` expansion (`2B`):** Inspect remote GEO file size and format upfront before downloading; keep well below the `5 GB` cost–benefit threshold and verify zero sample overlap with `AJ272` via pairwise IBS/IBD deduplication.
