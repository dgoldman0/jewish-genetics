# Study Design: `04_medieval_jewish_strata`

## Objective

Test the four-way medieval European Jewish stratification hypothesis across **both** 1348 CE Tàrrega (`PRJEB107193`) and 14th-century Erfurt (`PRJEB53475`, `PRJEB106907`, `AADR v66.p1`), anchored against 1190 CE Norwich (`PRJEB55223`) and ancient/medieval Mediterranean, Western European, North African, and Central/Eastern European reference populations from `AADR v66.p1`.

Specifically, evaluate four pre-registered questions:

1. **Four-way vs. three-way cladality (`qpWave`, all SNPs and transversions only):**
   - Primary four-way split:
     1. **`Tarrega_Iberian`** (`ROQ2`, `ROQ3`, `ROQ13`)
     2. **`Tarrega_West`** (`ROQ4`, `ROQ5`, `ROQ7` — plus kinship-free **`Tarrega_West_noROQ7`** = `ROQ4`, `ROQ5`)
     3. **`Erfurt_ME`** (evaluated both as **`Erfurt_ME_core`** [`12` peers excluding `I14852`] and **`Erfurt_I14852`** standalone, alongside pooled `Erfurt_ME`)
     4. **`Erfurt_EU`** (`11` burials, with `.AG` vs. `.SG` capture-technology controls)
     *(plus `Norwich_1190` [`SB604.SG`, `SB605.SG`, `SB676.SG`] as the Anglo-Norman/Northern French reference anchor).*
   - Explicitly test whether `Tarrega_West` and `Tarrega_Iberian` are cladal (`rank = 0`, 1 stream) or require distinct ancestry streams (`p < 0.05`).
   - Run a **zero-kinship cladality test** between `Erfurt_I14852` and `Tarrega_West_noROQ7` (`ROQ4`, `ROQ5`), and between `Erfurt_I14852` and `Erfurt_ME_core`, testing directly whether the four strata collapse into three ancestry streams (`Western_Bridge = Tarrega_West + I14852`) or remain four distinct streams across the full multi-group `qpWave` rank test.
2. **Unified rotating `ADMIXTOOLS 8.0.2` `qpAdm` modeling across all four strata (all SNPs and transversions only):**
   - Model `Tarrega_Iberian`, `Tarrega_West`, `Erfurt_I14852`, `Western_Bridge`, `Erfurt_ME_core`, `Erfurt_EU`, and `Norwich_1190` (plus pooled Tàrrega and pooled `Erfurt-ME`) using identical deep Right outgroups (`Mbuti`, `Han`, `Papuan`, `Karitiana`, `Russia_UstIshim`, `Russia_Kostenki`, `Ethiopia_Mota`, `Morocco_Iberomaurusian`, `Israel_Natufian`, `Turkey_N`, `Iran_GanjDareh_N`, `Georgia_Kotias`, `Luxembourg_Loschbour`, `Russia_Karelia_Mesolithic`, `Russia_Samara_EBA_Yamnaya`) and proximal ancient/medieval Left sources:
     - **Levantine:** `Israel_MLBA` / `Lebanon_IA3` / `Lebanon_ImperialRoman`
     - **Southern European / Italian:** `Italy_Lazio_ImperialRoman_Roman` / `Italy_Lazio_Medieval_EarlyModern` / `Italy_Sicily_IA`
     - **Western European / French–Iberian:** `France_Medieval` / `France_GrandEst_IA2` / `Spain_LateAntiquity_Christian` / `Spain_Medieval`
     - **North African (Maghrebi/Berber):** `Canary_Guanche` / `Algeria_Numidia_Roman_Berber` / `Tunisia_Punic_Africa`
     - **Central / Eastern European (Slavic / Germanic):** `Poland_EarlyMedieval_Slav` / `Germany_Drantum_Medieval_Saxon`
3. **Quantitative pool-vs.-split distortion audit:**
   - Measure the shift in `qpAdm` ancestry proportions, `hapROH` `MLE_ROH_Ne` (`ROQ4/5/7` vs. `ROQ2/3/13`; `Erfurt_ME_core` vs. `I14852`), pairwise Hudson `F_ST`, `4 × 4` cross-stratum diploid `ancIBD >= 8 cM` rates (from Study 3), and Behar et al. (2013) modern diaspora `f4` when Tàrrega or `Erfurt-ME` is pooled vs. stratified.
4. **Complete Tàrrega individual classification:**
   - Classify `ROQ1` and lower-coverage burials (`ROQ10`, `ROQ11`, `ROQ12`, `ROQ15`) on the `Tarrega_West` vs. `Tarrega_Iberian` ancestry axis (`f4`, `qpWave` where coverage permits, and diploid `ancIBD` for `ROQ1`).

## Pre-Registered Hypotheses

- **`H_4strata` (Four-stratum / two-by-two model):** `Tarrega_Iberian` carries elevated Iberian and North African (`Guanche`/`Berber`) ancestry relative to `Tarrega_West`; `Tarrega_West` and `I14852` form a Western/Franco-Mediterranean bridge (`~0%` Slavic, low-to-zero excess North African, lower founder bottleneck); `Erfurt_ME_core` carries tighter local founder drift/ROH and Southern European/Levantine balance; `Erfurt_EU` carries `~25–35%` Eastern/Central European (`Poland_EarlyMedieval_Slav`) admixture.
- **`H_3strata_collapsed` (Nested three-stream hypothesis):** `Tarrega_West_noROQ7` (`ROQ4`, `ROQ5`) and `Erfurt_I14852` (or `Erfurt_ME_core`) are statistically cladal on `qpWave` (`p >= 0.05` on both all SNPs and transversions), collapsing the four site-defined strata into three distinct ancestry streams (`Iberian/Maghrebi-shifted`, `Western/Franco-Mediterranean`, `East-Central European-admixed`).
- **`H_homogeneous_Tarrega` (Null model for Tàrrega):** `Tarrega_West` and `Tarrega_Iberian` are statistically cladal (`qpWave p >= 0.05` and identical `qpAdm` source proportions within `1 SE`).

## Hard Validation Gates

1. **Exact genotype extraction gate:** Re-extract `I14852.AG.TW` and `I14738.SG` directly from `AADR v66.p1` `2M` and verify `100.000%` allele identity against our verified public AADR grid (`erfurt_norwich_50_aut.npz`), plus `r > 0.999` allele-frequency concordance across `1000G CEU/EUR` controls.
2. **Capture-technology symmetry gate:** Verify that `Erfurt_EU` shotgun genomes (`I14738.SG`, `I14740.SG`, `I14847.SG`) and their matched Agilent 1240k replicates (`I14738.AG`, `I14740.AG`, `I14847.AG`) are strictly cladal on `qpWave` (`p > 0.05`) and yield consistent `qpAdm` weights within `1 SE` (controlling for `.AG` vs. `.SG` attraction artifacts, plus full transversion-only replication across all tests!).
3. **Published Waldman et al. (2022) `qpAdm` benchmark gate:** Confirm that `Erfurt_EU` fits with `~25–40%` Eastern/Central European (`Poland_EarlyMedieval_Slav`) ancestry whereas `Erfurt_ME_core` fits with `~0%` (`< 8%` or 2-way Levantine + Southern European `p > 0.05`).
4. **Strict public-data boundary:** Zero private genomes, family arrays, personal paths, or personal identifiers ingested, referenced, or emitted; record SHA-256 checksums of all public inputs in `outputs/inputs.tsv`.
