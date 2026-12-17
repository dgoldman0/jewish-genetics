# Within-Cohort Genetic Standing of `ROQ7` and `I14852` (`01_within_cohort_standing`)

## Summary

**`ROQ7` (1348 CE Tàrrega) and `I14852` (14th-century Erfurt, `Erfurt-ME`) stand at opposite, mirror-image extremes of their own burial assemblages and converge on the exact same intermediate genetic position across five independent tests.** Equalizing SNP density across all medieval burials reveals that `ROQ7` carries the highest modern Ashkenazi IBD sharing in Tàrrega (`2.2×–18×` above his Tàrrega peers), `I14852` carries the lowest modern Ashkenazi IBD sharing in `Erfurt-ME` (`2×–4×` below core `Erfurt-ME`), and the two meet at the identical value (`1.289` vs. `1.290 cM` per modern Ashkenazi control at `50,000` LD SNPs). Leave-one-out `f4` statistics excluding the relative pair, modern Behar 2013 diaspora `f4` contrasts (`Yoruba` outgroup), within-cemetery transversion mismatch (`P0_tv`), and projected Mediterranean-Jewish PCA (`PC3`) all place `ROQ7` and `I14852` at the same midpoint between Tàrrega and core `Erfurt-ME`.

This convergence is inconsistent with simple unidirectional models in which one burial belonged to core Tàrrega (`H3`) or core `Erfurt-ME` (`H2a`). Both genomes instead align with **`H1` (a shared intermediate Western/Franco-Mediterranean Jewish population—consistent with post-1306 French Jewish dispersal—splitting toward Thuringia and Catalonia)** together with **`H4` (internal stratification inside 1348 CE Tàrrega separating `ROQ7`/`ROQ4` from the more Iberian/Sephardic-shifted local cluster `ROQ2`/`ROQ13`)**.

---

## Five-Way Mirror-Image Convergence

| Independent Axis | `ROQ7` inside 1348 CE Tàrrega (`n = 8` `>= 200k` SNPs) | `I14852` inside `Erfurt-ME` (`n = 13` unique inds) | Exact Convergence (`ROQ7` vs. `I14852.AG.TW`) |
| :--- | :--- | :--- | :--- |
| **1. Downsampled `272`-AJ IBD (`50k` LD SNPs, 5 seeds)** | **#1 / 6** by `2.2×–18×`: `1.289 ± 0.066` total (`0.562` prim `cM/AJ`); next highest `ROQ4` (`0.594`), others `0.070–0.192` | **Last (`9th / 9` at `50k`, `11th / 11` at `40k`, `8th / 8` at `65k`)**: `1.290 ± 0.121` total (`0.551` prim `cM/AJ`); others `2.265–5.331` | **`1.289` vs. `1.290 cM/AJ`** (primary `0.562` vs. `0.551`) |
| **2. LOO `f4(CEU, X; Erfurt-ME_excl, Tàrrega_excl)`** | **Last (`8th / 8`) — sole Tàrrega burial pulling toward `Erfurt-ME`**: `all = -0.000280 (Z = -1.56)`, `tv = -0.000674 (Z = -1.95)` | **#1 / 13 across all 3 libraries** (`.AG.TW`, `.TW`, `.AG`): neutral (`all = -0.000151, Z = -1.00`; `tv = +0.000114`); all other `12` peers sit at `Z = -3.59` to `-9.61` | **`-0.00028` vs. `-0.00015`** (midpoint between `Erfurt-ME` `-0.0010` and Tàrrega `+0.0006`) |
| **3. LOO `f4(CEU, X; Erfurt-EU, Erfurt-ME_excl)`** | **#1 / 8** in Tàrrega: `all = +0.000884 (Z = +5.11)`, `tv = +0.001151 (Z = +3.35)` | **Last (`13th / 13`)** in `Erfurt-ME` (all SNPs): `+0.000714` (`.TW = +0.000736`, `.AG = +0.000556`) vs. `+0.00100` to `+0.00179` for all other `12` peers | **`+0.00088` vs. `+0.00071`** |
| **4. Modern `Yoruba` `f4`: Sephardic & Maghrebi vs. East AJ** | **Most Ashkenazi-shifted in Tàrrega**: `Seph = -0.000490` (`7th/8`), `Maghrebi = -0.001642` (`8th/8`) | **#1 / 13 most Sephardic & Maghrebi-shifted in `Erfurt-ME`**: `Seph = -0.000388` (`tv = +0.000052`), `Maghrebi = -0.001708` (all 3 libs top 3 on Moroccan/Maghrebi) | **`-0.00049` vs. `-0.00039`** (`Seph`); **`-0.00164` vs. `-0.00171`** (`Maghrebi`) |
| **5. Within-cemetery `P0_tv` centrality & projected PCA** | **Most peripheral (`8th / 8`, `own_tv = 1.0090`)**, closer to `Erfurt-ME_excl` (`0.9970`) than Tàrrega; **#1** in Tàrrega on West Eurasian `PC1` (`-0.41`) and Med-Jewish founder-drift `PC3` (`+13.88`) | **Most peripheral on single libs (`.AG = 0.9990`, `.TW = 0.9986`)**, merged `.AG.TW` closer to `Tàrrega_excl` (`0.9899`) than `Erfurt-ME` (`0.9936`); **last** in `Erfurt-ME` on Med-Jewish `PC3` (`+12.91`) | **Both closer to the other cemetery than their own**; `PC3`: `+13.88` vs. `+12.91`; West Eurasian `PC1–2` dist `1.69` |

---

## Visual Summary

![Coverage-matched 272-Ashkenazi IBD and leave-one-out Erfurt-ME vs. Tàrrega f4](figures/fig1_mirror_standing.png)

![Projected Mediterranean-Jewish PCA founder-drift axis and within- vs. cross-cohort P0_tv distance](figures/fig2_pca_and_centrality.png)

---

## Detailed Quantitative Findings

### 1. Coverage-Downsampled `272`-Ashkenazi IBD (`outputs/downsampled_aj272_ibd.tsv`)
Downsampling all eligible genomes to identical Tier-2 LD-SNP call counts (`50,000`, `65,000`, and `40,000` LD SNPs across `5` fixed seeds, with proportional thinning of unpruned audit sites) controls for SNP-density differences and shows no detectable capture-versus-shotgun bias (`I14738.AG` vs. `.SG`: `3.26` vs. `3.47 cM/AJ`; `I14740.AG` vs. `.SG`: `3.67` vs. `3.49 cM/AJ`; `I14847.AG` vs. `.SG`: `2.59` vs. `2.79 cM/AJ` at `65k` LD SNPs).

- **Inside Tàrrega (`50k` LD SNPs):** `ROQ7` leads at `11.60 ± 1.52` primary segments (`0.562 ± 0.058 cM/AJ`) and `26.60 ± 1.34` total segments (`1.289 ± 0.066 cM/AJ`), followed by `ROQ4` (`3.20 ± 1.64` prim / `0.594 ± 0.182 cM/AJ` total), `ROQ3` (`0.192`), `ROQ2` (`0.172`), `ROQ13` (`0.111`), and `ROQ5` (`0.070`). At `40k` LD SNPs, `ROQ7` remains `#1` (`0.610 cM/AJ`) ahead of `ROQ1` (`0.239`) and `ROQ4` (`0.169`).
- **Inside `Erfurt-ME` (`50k` LD SNPs):** Core `Erfurt-ME` burials carry high modern Ashkenazi sharing (`I14903 = 5.331`, `I13863 = 5.105`, `I14741 = 4.052`, `I13865 = 3.020`, `I13864 = 2.432`, `I13867 = 2.424`, `I14736 = 2.265 cM/AJ`), exceeding `Erfurt-EU` (`0.891–1.986 cM/AJ`) once shotgun coverage is equalized. `I14852` sits dead last in `Erfurt-ME` across all three matched coverage tiers (`ds_40k`: `0.831 cM/AJ`; `ds_50k`: `1.290 cM/AJ` merged / `1.650` Twist; `ds_65k`: `2.841 cM/AJ` merged / `3.161` Twist), matching `ROQ7` (`1.289 cM/AJ`) and 1190 CE Norwich `SB605.SG` (`1.288 cM/AJ`).

### 2. Ancient/Medieval and Modern Diaspora `f4` Axes (`outputs/f4_ancient_axes.tsv`, `outputs/f4_modern_diaspora.tsv`)
- **Cross-site symmetry (`LOO_Tarrega_over_ErfurtME`, `LOO_Tarrega_over_ErfurtEU`):** Removing both `ROQ7` and `I14852` from reference pools leaves all `12` other `Erfurt-ME` individuals tightly bound to `Erfurt-ME` (`Z = -3.59` to `-9.61` all SNPs; `-1.13` to `-5.77` TV). `I14852` alone sits neutral between `Erfurt-ME` and Tàrrega across all three libraries (`I14852.AG.TW`: `all = -0.000151, Z = -1.00`, `tv = +0.000114, Z = +0.42`; `I14852.AG`: `tv = +0.000952, Z = +2.35`) and posts the strongest Erfurt transversion pull toward `Tàrrega_excl_ROQ7` over `Erfurt-EU` (`tv = +0.001003, Z = +3.83`, replicated in `.TW` `Z = +2.68` and `.AG` `Z = +2.69`). Inside Tàrrega, `ROQ7` is the sole burial leaning toward `Erfurt-ME_excl` over his own site (`all = -0.000280`, `tv = -0.000674`) and ranks `#1` on `LOO_Norwich_over_Tarrega` (`tv = +0.000796, Z = +1.80`).
- **Modern diaspora symmetry (`Yoruba` outgroup, `154,998` clean Behar 2013 SNPs):** On `f4(Yoruba, X; Sephardic_Jews, FranceJewF)`, core `Erfurt-ME` pulls strongly toward French Ashkenazi (`+0.00125` to `+0.00305`, `Z = +3.2` to `+8.3`), and `I14852` sits at the bottom of `Erfurt-ME` (`+0.000731` `.AG.TW`, `+0.000730` `.AG`, `+0.000903` `.TW`), immediately above `ROQ4` (`+0.000394`) and `ROQ7` (`+0.000285`). On `Sephardic_over_AshkE`, `MoroccoJew_over_AshkE`, and `MaghrebiJew_over_AshkE`, `I14852` ranks `#1` in `Erfurt-ME` toward Sephardic/Maghrebi Jewish pools and `ROQ7` sits at the Ashkenazi-shifted end of Tàrrega.
- **Internal Tàrrega substructure (`H4`):** Inside 1348 CE Tàrrega, `ROQ2` and `ROQ13` (3rd–4th-degree local kin) cluster strongly on the local Tàrrega / Sephardic side (`LOO_Tarrega_over_ErfurtME`: `ROQ2 Z = +7.40` all / `+4.08` TV, `ROQ13 Z = +6.20` all; `Sephardic_over_AshkE`: `ROQ13 = +0.00033`, `ROQ2 = +0.00010`), paired with low `50k` Ashkenazi IBD (`0.172` and `0.111 cM/AJ`). `ROQ4` forms an intermediate bridge between `ROQ7` and local Tàrrega (`50k` AJ IBD `0.594 cM/AJ`, `LOO_ErfurtME_over_ErfurtEU TV Z = +3.80`, `LOO_Tarrega_over_ErfurtME TV Z = -2.38`, `Sephardic_over_AshkE = -0.00060`).
- **Ancestry proportions vs. shared drift:** On deep regional contrasts (`AncIberia_over_MedItaly`, `AncLevant_over_TSI`, `Punic_over_ImpRome`, `Spaniards_over_ItalySouth`), Tàrrega and `Erfurt-ME` carry virtually identical broad Mediterranean/Levantine proportions (within single-genome `f4` SE bounds); the sharp separation between `ROQ7`/`I14852` and their local peers arises primarily on **Jewish founder-drift and shared-haplotype axes** (`Erfurt-ME` vs. Tàrrega drift, modern Ashkenazi vs. Sephardic/Maghrebi drift, `med_jewish PC3`, and coverage-matched `272`-AJ IBD).

### 3. Contamination and Capture-Technology Audit
AADR v66.p1 flags minor mtDNA contamination (`mtcontam = [0.954, 0.978]`) on `I14852.TW`, raising the question of whether modern European contamination could artificially pull `I14852` away from `Erfurt-ME`. Three independent controls argue against a contamination explanation:
1. **Direction of shift is opposite to European contamination:** On `MedPoland_over_AncLevant_TSIout` (`tv = -0.000690, Z = -2.01`; `.TW = -0.000862, Z = -2.37`) and `EastEur_over_Sicily` (`tv = +0.000425`, below the `Erfurt-ME` median), `I14852` shows zero Northern/Eastern European shift and pulls strongly toward `Tàrrega_excl_ROQ7` over `Erfurt-EU` (`tv Z = +3.83`) and toward Sephardic/Moroccan Jews over Eastern Ashkenazi.
2. **Replication in unflagged `I14852.AG`:** The separate 2022 Agilent library (`I14852.AG`, carrying zero contamination warning in AADR) independently reproduces `#1` standing in `Erfurt-ME` on `LOO_Tarrega_over_ErfurtME` (`tv = +0.000952, Z = +2.35`), `LOO_Tarrega_over_ErfurtEU` (`tv = +0.001089, Z = +2.69`), `MaghrebiJew_over_AshkE`, and peripheral `own_group_mean_p0_tv` (`0.9990`, closer to Tàrrega at `0.9770`).
3. **Uncontaminated male `ROQ7`:** `ROQ7` carries `< 0.5%` male `chrX` contamination (`0/36` hets at `DP >= 4`) and produces the exact mirror-image shift in Tàrrega across all five modules.

---

## Hypothesis Assessment and Next Step

- **`H1` (Shared intermediate Western/Franco-Mediterranean diaspora origin splitting toward Erfurt and Catalonia):** **Strongly supported** by the five-way convergence of `ROQ7` and `I14852` onto the same intermediate drift/IBD/PCA coordinates alongside peripheral standing inside both local cemeteries.
- **`H4` (Internal Tàrrega substructure):** **Supported** by the clean separation of `ROQ7` and `ROQ4` from the local `ROQ2`/`ROQ13` cluster along both `Erfurt-ME` affinity and coverage-matched `272`-AJ IBD.
- **`H2a` (Intact core `Erfurt-ME` family) and `H3` (Core Tàrrega family):** **Disfavored** in pure form because `I14852` departs from core `Erfurt-ME` and `ROQ7` departs from core Tàrrega across all five metrics.
- **Open refinement (`H1` vs. `H2b` cross-regional marriage):** Whether `ROQ7` and `I14852` both belong to an intermediate-bottleneck Franco-Mediterranean pool (`H1`) or whether `ROQ7` specifically reflects a paternal `I14852`-lineage father marrying a local Catalan Jewish mother (`H2b`, predicting suppressed `4–20 cM` ROH in `ROQ7`) is directly testable in **`02_hap_roh_bottleneck/`** via `hapROH`.

---

## Files and Verification

- **Design & scripts:** [`DESIGN.md`](DESIGN.md), [`ibd_hmm_2state.c`](ibd_hmm_2state.c), [`ibd_hmm.py`](ibd_hmm.py), [`run_analysis.py`](run_analysis.py), [`make_figures.py`](make_figures.py), [`verify.py`](verify.py).
- **Verified outputs (`8` TSVs):** [`inputs.tsv`](outputs/inputs.tsv), [`f4_ancient_axes.tsv`](outputs/f4_ancient_axes.tsv), [`f4_modern_diaspora.tsv`](outputs/f4_modern_diaspora.tsv), [`p0_centrality.tsv`](outputs/p0_centrality.tsv), [`downsampled_aj272_ibd.tsv`](outputs/downsampled_aj272_ibd.tsv), [`pca_west_eurasian.tsv`](outputs/pca_west_eurasian.tsv), [`pca_med_jewish.tsv`](outputs/pca_med_jewish.tsv), [`pca_centroid_distances.tsv`](outputs/pca_centroid_distances.tsv).
- **Figures:** [`fig1_mirror_standing.pdf`](figures/fig1_mirror_standing.pdf) / [`.png`](figures/fig1_mirror_standing.png), [`fig2_pca_and_centrality.pdf`](figures/fig2_pca_and_centrality.pdf) / [`.png`](figures/fig2_pca_and_centrality.png).
- **Independent verification:** `python3 -B tarrega_erfurt_kinship/01_within_cohort_standing/verify.py` verifies all 6 integrity suites in `< 1` second.
