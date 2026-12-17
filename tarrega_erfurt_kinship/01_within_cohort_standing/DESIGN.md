# Study Design: `01_within_cohort_standing`

## Objective

Quantify the individual genetic standing of 1348 CE Tàrrega male `ROQ7` relative to all other Tàrrega (`Les Roquetes`) burials (`n = 11`) and 14th-century Erfurt female `I14852` (grave 41, `Erfurt-ME`) relative to all other Erfurt burials (`n = 33`, `44` library rows) alongside 1190 CE Norwich (`n = 6`), using strictly public ancient and modern datasets.

## Pre-Registered Modules and Metrics

1. **Full-density ancient and medieval `f4` battery (`1,145,078` AADR 2M SNPs; All SNPs and Transversions only; `5 cM` weighted block-jackknife SEs):**
   - Leave-one-out cross-site affinity: `f4(CEU, X; Erfurt_EU_excl, Erfurt_ME_excl)`, `f4(CEU, X; Erfurt_EU_excl, Tarrega_excl)`, and `f4(CEU, X; Erfurt_ME_excl, Tarrega_excl)`, removing `X`, `ROQ7`, `I14852`, and first-degree relatives of `X` from target reference pools.
   - Regional ancient/medieval axes: `Ancient_Iberia` vs. `Medieval_Italy`/`TSI`, `Ancient_Punic_Tunisia` vs. `Ancient_Imperial_Italy`/`TSI`, `Ancient_Levant` vs. `TSI`, `Ancient_Imperial_Italy` vs. `TSI`, `Medieval_Poland` vs. `Ancient_Levant` (outgroup `TSI`), `Medieval_Germany` vs. `Ancient_Levant` (outgroup `TSI`), and `AJ_272` vs. `Medieval_UK` (`CEU` outgroup).
2. **Modern Jewish diaspora and Mediterranean `f4` battery (`~155,000` Behar 2013 SNPs matched to AADR 2M; `Yoruba` outgroup; All SNPs and Transversions only):**
   - Jewish diaspora contrasts: `Ashkenazi_East` vs. `Sephardic_Jews`, `Morocco_Jews`, `Maghrebi_Jews_all`, `ItalyJew`, `FranceJewF`, `Ashkenazi_West`, plus `ItalyJew` vs. `Sephardic_Jews`, `ItalyJew` vs. `Morocco_Jews`, and `Sephardic_Jews` vs. `FranceJewF`.
   - Non-Jewish West Eurasian gradients: `Sicily`/`ItalyAbruzzo` vs. `Spaniards`, `Moroccans`, `Lebanese_Druze`, and `Poland_Lithuania`, plus `Spaniards` vs. `French`.
3. **Within-cemetery and cross-cemetery `P0` centrality (`1,145,078` SNPs; All SNPs and Transversions only):**
   - Normalized pairwise mismatch `P0` scaled to the empirical unrelated Tàrrega–Erfurt median across all `61` medieval Jewish rows (`11` Tàrrega, `44` Erfurt, `6` Norwich), reporting per-individual mean/median `P0_tv` and `P0_all` to own cemetery (excluding self, duplicate libraries, and 1st-degree kin), `Erfurt-ME`, `Erfurt-EU`, `Tarrega`, and `Norwich_primary`.
4. **Coverage-downsampled `272`-Ashkenazi IBD calibration (`232,939` matched / `134,042` LD-pruned SNPs):**
   - Calibrated 2-state Forward-Backward IBD HMM (`r_enter = 0.06`, `r_exit = 12.5`, `eps = 0.015`, `pi1 = 0.005`, Primary `>= 5.0 cM`, `LLR >= 18`, `IBS0 <= 0.62`, `TV_LLR > 0`; Secondary `>= 4.5 cM`, `LLR >= 14`, `IBS0 <= 0.60`, `TV_LLR > 0`; excluding long-LD regions and `>= 3 Mb` gaps).
   - Run at full coverage and uniformly downsampled to `65,000`, `50,000`, and `40,000` called Tier-2 LD SNPs (with proportional thinning of unpruned audit sites) across `5` fixed random seeds (`101–105`).
5. **Least-squares projected West Eurasian and Jewish PCA (`~130k–155k` Behar 2013 SNPs):**
   - Two modern scaffolds: (a) broad West Eurasian + North African + Jewish (`~850` modern individuals), and (b) focused Mediterranean + Jewish diaspora (`~390` modern individuals).
   - Unbiased least-squares projection `(L_m^T L_m)^{-1} L_m^T z_m` of all `61` medieval Jewish rows (both All SNPs and Transversions only) to eliminate zero-imputation shrinkage across variable SNP counts, reporting PC coordinates and distances to cohort centroids.

## Hard Validation Gates

1. **Behar 2013 allele alignment gate:** After dropping array-discordant sites (`|p_EUR - af_eur| > 0.25`), aligned `khazar3` European (`n = 132`) vs. AADR `af_eur` must achieve Pearson `r > 0.992` (`|mean_diff| < 0.005`) and `khazar3` Ashkenazi (`n = 21`) vs. `272` Gladstein–Hammer `af_aj` must achieve `r > 0.970` (matching the `n = 21` binomial sampling ceiling of `0.976`) and `|mean_diff| < 0.005`.
2. **Full-coverage IBD reproduction gate:** Under the unified strict audit (`tv_llr > 0`, `cm_per_mb >= 0.25`, `max_gap_mb < 3.0`, `n_called_ld >= 45`, `long_ld_flag == none`), standalone `ibd_hmm_2state.c` must reproduce all seven full-coverage Tàrrega primary counts (`ROQ4 = 80`, `ROQ2 = 44`, `ROQ3 = 28`, `ROQ7 = 12`, `ROQ13 = 5`, `ROQ5 = 0`, `ROQ1 = 1`) exactly, applying the identical strict filter across Erfurt and Norwich.
3. **Cross-library invariance gate:** Separate libraries of `I14852` (`.AG`, `.TW`, `.AG.TW`) and shotgun/capture technical replicates (`I14738`, `I14740`, `I14847`) must project consistently in PCA and agree in `f4` direction across All SNPs and Transversions.
4. **Strict public-data boundary:** Zero private genotypes or personal identifiers loaded, stored, or emitted.
