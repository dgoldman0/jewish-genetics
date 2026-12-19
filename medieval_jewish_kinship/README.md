# Medieval Jewish Kinship Discovery and Pedigree Validation (`medieval_jewish_kinship`)

Systematic kinship screening, raw-genotype tract verification, chromosome X compatibility auditing, and empirical-background-calibrated diploid Mendelian pedigree modeling across all `50` published medieval Jewish burials (`11` 1348 CE Tàrrega, `33` 14th-century Erfurt, `6` 1190 CE Norwich) and `5,876` historical West Eurasian, North African, and Near Eastern `AADR v66.p1` genomes (`500 BCE–1850 CE`). Pre-registered design, gates, and identifiability bounds are archived in [`DESIGN.md`](DESIGN.md).

## Key Findings

1. **Full pedigree validation of `ROQ2 × ROQ13` (1348 CE Tàrrega, `FS 166` vs. `FS 54`):** Double-centering against a `500`-genome historical West Eurasian/Mediterranean reference panel resolves the pooled-`p0` normalization bias that caused `READv2` (`P0_mean = 1.031`) to classify `ROQ2 × ROQ13` as unrelated, recovering the pair at $R_{\mathrm{dc,all}} = 0.9558$ ($Z_{\mathrm{all}} = +10.68$), $R_{\mathrm{dc,tv}} = 0.9580$ ($Z_{\mathrm{tv}} = +6.75$), and Stage 2 `pHMM` $\mathrm{LLR} = +47.69 / +24.48$. Unphased diploid GP-Cotterman calling expands `ancIBD`'s `252.63 cM` (`14` tracts, max `48.06 cM`) to **`332.96 cM`** (`20` tracts, max `54.78 cM`, `0.0 cM` `IBD2`, `GP >= 0.99` `IBS0 = 0.00211` inside vs. `0.04312` outside). Imputation-free raw `AADR 2M` mismatch drops inside both `ancIBD` (`ratio = 0.7423`, $Z = +14.22$) and the `+80 cM` `uHMM`-only extension (`ratio = 0.8235`, $Z = +6.08$; raw TV inside `uHMM` `0.7290`, $Z = +9.89$), implying **`352.2 cM` (all) / `387.6 cM` (TV)**. On non-PAR `chrX`, ploidy-aware unphased HMM expands `ancIBD`'s `20.89 cM` to **`29.85 cM`** (`Xq22–Xq27`: `106.9–118.2 Mb` and `123.6–139.3 Mb`) with **`3 / 5,811` opposite homozygotes (`IBS0 = 0.00052` vs. `0.10679` outside, `205×` collapse)**. Calibrated against empirical unrelated Tàrrega background (`24.5 cM` `uHMM` / `8.5 cM` `ancIBD`), `ROQ2 × ROQ13` receives **`95.2%` combined 4th–5th degree posterior weight** (`42.3%` 4th degree, `52.9%` 5th degree, `4.6%` 6th, `0.0%` 3rd, `0.0%` unrelated; `1D`: `52.5%` 4th / `44.1%` 5th). Sharing `29.85 cM` on `chrX` between male `ROQ2` (`mt U4a2`, `Y E-CTS9507`) and female `ROQ13` (`mt H1bo`) requires transmission through `ROQ2`'s mother without consecutive male-to-male steps, while distinct `mtDNA` excludes strictly matrilineal paths.
2. **Newly surfaced Tàrrega kinship among un-imputed burials — `ROQ2 × ROQ12` (`FS 166` vs. `FS 164`):** Screening the `14` previously un-imputed burials recovered **`ROQ2 × ROQ12`** (`ROQ12`: `FS 164 UE 1213`, female, `mt K1a1b1a`, `103,268` SNPs, omitted from Study 3 imputation) at $R_{\mathrm{dc,all}} = 0.9498$ ($Z_{\mathrm{all}} = +6.38$), $R_{\mathrm{dc,tv}} = 0.9431$ ($Z_{\mathrm{tv}} = +3.88$), symmetric genome-wide TV sharing (`k1_alt = +0.110`, `k1_ref = +0.100`), clean `hg19` reference balance (`0.5205`), and clean `G/C`-vs-`A/T` balance (`0.4881`). Across its three Stage 2 `pHMM` regions (`chr10: 25.1–99.1 Mb`, `chr15: 27.8–86.4 Mb`, `chr20: 5.2–55.7 Mb`; `6,603` raw SNPs, `1,186` TVs), raw un-imputed `p0` collapses to **`0.7671` (`Z = +7.60`, all SNPs)** and **`0.7087` (`Z = +4.56`, TV)**, implying **`222.1 cM` (all) / `271.1 cM` (TV)** genome-wide `IBD1`. `ROQ12 × ROQ13` shows no sharing across those three intervals (`ratio = 0.991`, `Z = +0.25`), linking `ROQ2` (`FS 166`) independently to both `ROQ13` (`FS 54`) and `ROQ12` (`FS 164`) across three distinct July 1348 burial pits. By contrast, `ROQ10 × ROQ13` (`FS 162` vs. `FS 54`, shared `mt H1bo`) shows no transversion-replicated autosomal kinship ($R_{\mathrm{dc,tv}} = 0.9805$, $Z_{\mathrm{tv}} = +1.00$).
3. **Unannotated Erfurt kinships separated from founder-bottleneck endogamy, plus cross-site `chrX` link (`ROQ7 × I14736`):** Empirical unrelated `uHMM` sharing averages **`99.9 ± 51.0 cM`** within `Erfurt-ME` (`n = 64`) and **`50.7 ± 29.6 cM`** within `Erfurt-EU` (`n = 53`). Incorporating these exact stratum backgrounds separates genuine extended relatives—**`I13863 × I14851`** (`432.7 cM` `uHMM`, raw `Z_anc = +13.94`, `Z_uonly = +5.32`, raw implied `347–394 cM`; **`96.6%` 4th–5th degree** [`61.3%` 4th, `35.3%` 5th, `0.0%` unrelated]) and **`I14741 × I14903`** (`296.4 cM` `uHMM`, raw `Z_anc = +11.51`, `Z_uonly = +5.36`, raw implied `340–342 cM`; **`79.3%` 5th–6th degree** [`48.9%` 5th, `30.4%` 6th])—from background-overlapping pairs (`I13863 × I13870` `229.0 cM`: `14.8%` unrelated; `I14847 × I13866` `139.3 cM`: `74.2%` 6th–7th, `11.6%` unrelated; `I14738 × I13869` `89.4 cM`: `40.4%` unrelated; `ROQ7 × I13870` `106.7 cM`: `82.3%` 6th–7th, `7.1%` unrelated). Unphased `chrX` auditing also recovers two clean `M × F` tracts missed by phased `ancIBD`: `I13865 × I13863` (`38.81 cM`, `IBS0 = 0.00216` vs. `0.10727` outside) and cross-site **`ROQ7 (M, Tàrrega) × I14736 (F, Erfurt-ME)` (`21.38 cM` [`128.0–142.5 Mb`], `0 / 2,720` opposite homozygotes vs. `0.13943` outside)**, adding a direct maternal-side `chrX` link from 1348 CE Tàrrega to 14th-century Erfurt.
4. **Forensic `AADR v66.p1` `ATLAS` transversion artifact and Norwich raw-TV verification:** Auditing unexpected transversion inflation on `SB605.SG × SB676.SG` ($R_{\mathrm{dc,tv}} = 0.7949$) and `SB676.SG × ST2814.SG` (`Belgium_HighMedieval`, $R_{\mathrm{dc,tv}} = 0.9208$) revealed that `ATLAS`-recalibrated `.SG` BAMs in `AADR v66.p1` suppress `A` at `A/C` transversions and `T` at `G/T` transversions (`SB676`: `68.2% C / 69.7% G`; `SB605`: `63.7% / 63.8%`; `SB604`: `60.1% / 60.6%`; `SB696`: `57.9% / 64.0%`; `ST2814.SG`: `57.1% / 55.7%` vs. `48.6–51.3%` in clean Erfurt/Tàrrega libraries), creating uniform spurious identity between any two `ATLAS`-recalibrated libraries even on transversions. Partitioning raw `AADR` transversions strictly *inside* vs. *outside* clean-BAM `ancIBD` segments cancels this uniform bias: within Norwich, `SB605 × SB676` (`ratio = 0.7108`, $Z = +8.53$, raw-TV implied `249.5 cM`), `SB696 × SB605` (`0.7159`, $Z = +6.83$, implied `296.4 cM`), and `SB696 × SB676` (`0.8282`, $Z = +4.51$, implied `296.8 cM`) align with real `~250–300 cM` sharing rather than `519 cM` `uHMM` over-merging; cross-site, `SB605 × I14736` (`0.6754`, $Z = +6.10$, implied `117.5 cM` vs. `209.3 cM` `uHMM`) and `SB676 × ROQ7` (`0.7750`, $Z = +4.28$, implied `84.5 cM` vs. `182.4 cM` `uHMM`) support the `~90–100 cM` `ancIBD` calls while showing that `uHMM` over-merged low-coverage/endogamous short tracts on Norwich pairs.
5. **Wider `500 BCE–1850 CE` historical `AADR v66.p1` screen (`273,243` cross-pairs across `5,876` genomes):** Zero non-Norwich `focal Jewish × historical AADR` pairs reach Tier-1 kinship support (`0 / 353` non-`_d` queued pairs), and the transversion European profile audit across `5,154` genomes (`>= 50k` SNPs) yields no unannotated high-coverage medieval European burial reproducing Norwich's combined founder-drift signature alongside close kinship to the `50`-genome Jewish panel.

---

## 1. Stage 1–2 Validation Gates & Screen Summary

`stage1_extract_historical_aadr.py` streamed `AADR v66.p1` `2M.geno.zst` onto the `1,145,078`-SNP autosomal grid (`5,939` rows in [`outputs/historical_roster.tsv`](outputs/historical_roster.tsv): `33` Erfurt primaries + `7` Erfurt `.AG` technical replicates + `6` Norwich + `11` Tàrrega + `5,876` `500 BCE–1850 CE` West Eurasian/North African/Near Eastern `PASS` genomes + `6` `Yoruba.DG`). `stage2_jewish_and_historical_screen.py` masked MHC and `chr8p23` (`737,333` polymorphic SNPs, `123,100` TVs) and double-centered every individual against `500` geographically stratified non-Jewish historical genomes (`47` countries; `95,963` distant baseline pairs calibrated to median $R_{\mathrm{dc,all}} = 1.0002$, $R_{\mathrm{dc,tv}} = 0.9997$):

| Gate | Benchmark | Observed Result ([`outputs/stage2_validation_gates.tsv`](outputs/stage2_validation_gates.tsv)) | Status |
|---|---|---|---|
| **Gate 0** | Allele polarity (`ROQ7 × I14852.AG.TW`) | `248,045` SNPs, `p0 = 0.15489`, `r = +0.5083` | **PASS** |
| **Gate 1** | `7` Erfurt tech duplicates + `3` Norwich archive-triplet pairs | Independent pairs `Rdc_tv = 0.40–0.49`; merged `.AG.TW` subsets `0.13–0.20` | **PASS** |
| **Gate 2** | Annotated Jewish kin controls (`ov >= 3k`) | `5 / 5` recovered (`I13869×I14904`, `I14850×I14853`, `I14850/I14853×I14898`, `ROQ7×I14852`); `I14848/I14854/I14855` have `164–417` overlapping SNPs (below `3k` floor) | **PASS** |
| **Gate 3** | `300` random non-Jewish distant negative controls (`>= 1,000 km`) | `0 / 300` Tier-1 flagged (max $Z_{\mathrm{all}} = 4.08$, $Z_{\mathrm{tv}} = 2.43$, $\mathrm{LLR}_{\mathrm{all}} = 4.23$, $\mathrm{LLR}_{\mathrm{tv}} = 3.93$) | **PASS** |
| **Gate 4** | Diploid Mendelian gene-dropping calibration (`10` kinship classes) | Every class within `0.03–0.86%` of exact theoretical autosomal mean | **PASS** |

![Stage 2 Double-Centered Kinship Screen and ATLAS G/C-over-A/T Audit](figures/fig1_stage2_screen_and_atlas_audit.png)

---

## 2. Raw-Genotype Tract Verification, `chrX` Audits, and Stratum-Calibrated Pedigrees

All Stage 3a metrics are tabulated in [`outputs/stage3a_te32_uhmm_allpairs.tsv`](outputs/stage3a_te32_uhmm_allpairs.tsv), [`outputs/stage3a_stratum_bg_summary.tsv`](outputs/stage3a_stratum_bg_summary.tsv), [`outputs/stage3a_raw_p0_tract_verification.tsv`](outputs/stage3a_raw_p0_tract_verification.tsv), [`outputs/stage3a_candidate_tracts_detail.tsv`](outputs/stage3a_candidate_tracts_detail.tsv), [`outputs/stage3a_chrx_audit.tsv`](outputs/stage3a_chrx_audit.tsv), [`outputs/stage3a_pedigree_posteriors.tsv`](outputs/stage3a_pedigree_posteriors.tsv), [`outputs/stage3a_roq2_roq13_chrx_topologies.tsv`](outputs/stage3a_roq2_roq13_chrx_topologies.tsv), and [`outputs/stage3a_roq2_roq12_raw_audit.tsv`](outputs/stage3a_roq2_roq12_raw_audit.tsv):

| Pair (Context / Stratum) | Stage 2 $Z_{\mathrm{all}} / Z_{\mathrm{tv}}$ | `ancIBD` / `uHMM` (`cM`) | `uHMM` `IBS0` (in / out) | Raw `p0` ratio in `anc` / `uHMM-only` (`Z`) | Raw implied (`all / TV cM`) | `chrX` (`uHMM`, `IBS0` in / out) | Stratum-Calibrated 4D Degree Posterior |
|---|---|---:|---|---:|---:|---|---|
| **`ROQ7 × I14852.AG.TW`** *(bench, cross-site)* | `+17.8 / +10.2` | `784.6 / 1,183.0` | `0.00086 / 0.0374` | `0.757 (+19.1)` / `0.750 (+14.1)` | `1,182 / 1,121` | `0.0 cM` (`0.1488`) | `89.5%` 3rd, `10.5%` 2nd |
| **`ROQ2 × ROQ13`** *(Tàrrega `FS166 × FS54`)* | **`+10.7 / +6.8`** | **`252.6 / 333.0`** | **`0.00211 / 0.0431`** | **`0.742 (+14.2)` / `0.824 (+6.1)`** | **`352 / 388`** | **`29.9 cM` (`0.00052 / 0.1068`)** | **`42.3%` 4th, `52.9%` 5th** (`0.0%` unrel.) |
| **`ROQ2 × ROQ12`** *(NEW, Tàrrega `FS166 × FS164`, un-imp.)* | **`+6.4 / +3.9`** | `150.4 / 70.4` *(pHMM)* | — *(un-imputed)* | **`0.767 (+7.6)` all / `0.709 (+4.6)` TV** | **`222 / 271`** | Pending Stage 3b | Consistent with **4th–5th deg** (pending BAMs) |
| **`I13863 × I14851`** *(`Erfurt-ME`, unannot.)* | **`+9.1 / +5.4`** | **`304.1 / 432.7`** | **`0.00165 / 0.0375`** | **`0.748 (+13.9)` / `0.844 (+5.3)`** | **`394 / 347`** | `100.3 cM` (`0.0277 / 0.0310`, flat) | **`61.3%` 4th, `35.3%` 5th** (`0.0%` unrel.) |
| **`I14741 × I14903`** *(`Erfurt-ME`, unannot.)* | **`+6.6 / +4.3`** | **`244.6 / 296.4`** | **`0.00192 / 0.0410`** | **`0.732 (+11.5)` / `0.840 (+5.4)`** | **`342 / 340`** | `86.4 cM` (`0.0122 / 0.0386`) | **`48.9%` 5th, `30.4%` 6th** (`0.0%` unrel.) |
| `I13863 × I13870` *(`Erfurt-ME`)* | `+5.6 / +2.6` | `147.2 / 229.0` | `0.00464 / 0.0365` | `0.639 (+8.1)` / `0.808 (+6.0)` | `342 / 288` | `0.0 cM` (`0.0933`) | `34.0%` 6th, `27.3%` 7th, `22.5%` 5th, `14.8%` BG |
| `I13865 × I13863` *(`Erfurt-ME`, M×F)* | `+3.0 / +2.4` | `129.9 / 145.5` | `0.00166 / 0.0417` | `0.682 (+5.1)` / `0.865 (+4.1)` | `211 / 218` | **`38.8 cM` (`0.00216 / 0.1073`)** | Extended `Erfurt-ME` (`chrX` shared) |
| `I14847 × I13866` *(`Erfurt-EU`)* | `+4.2 / +3.2` | `102.2 / 139.3` | `0.00700 / 0.0487` | `0.729 (+8.2)` / `0.838 (+3.4)` | `149 / 143` | `0.0 cM` (`0.2295`) | `39.1%` 6th, `35.1%` 7th, `13.9%` 5th, `11.6%` BG |
| `I14738 × I13869` *(`Erfurt-EU`)* | `+4.1 / +3.6` | `94.2 / 89.4` | `0.00194 / 0.0468` | `0.815 (+5.8)` / `0.888 (+0.8)` | `78 / 123` | `11.6 cM` (`0.0059 / 0.0487`) | `40.4%` Unrel. BG, `38.2%` 7th, `18.8%` 6th |
| `ROQ7 × I13870` *(cross-site, maternal copy)* | `+3.4 / +1.6` | `80.2 / 106.7` | `0.00734 / 0.0336` | `0.799 (+6.6)` / `0.861 (+2.5)` | `88 / 44` | `0.0 cM` (`0.2363`) | `42.7%` 7th, `39.6%` 6th, `10.4%` 5th, `7.1%` BG |
| `ROQ7 × I14736` *(cross-site, M×F)* | `+2.8 / +1.5` | `55.9 / 68.4` | `0.00507 / 0.0401` | `0.741 (+5.0)` / `0.705 (+2.4)` | `91 / 107` | **`21.4 cM` (`0.00000 / 0.1394`)** | Maternal-side cross-site `chrX` link |
| `SB605 × SB676` *(Norwich, TV-gated)* | *ATLAS skewed* | `192.1 / 237.0` | — | **`0.711 (+8.5)` TV in `ancIBD`** | `— / 250` | Pending Stage 3b | Real `~250 cM` sharing (not 1st deg) |
| `SB696 × SB605` *(Norwich, TV-gated)* | *ATLAS skewed* | `229.7 / 367.2` | — | **`0.716 (+6.8)` TV in `ancIBD`** | `— / 296` | Pending Stage 3b | Real `~296 cM` sharing (`uHMM` inflated) |
| `SB696 × SB676` *(Norwich, TV-gated)* | *ATLAS skewed* | `380.4 / 518.7` | — | **`0.828 (+4.5)` TV in `ancIBD`** | `— / 297` | Pending Stage 3b | Real `~297 cM` sharing (`uHMM` inflated) |
| `SB605 × I14736` *(Norw × Erf-ME, TV)* | *ATLAS skewed* | `99.6 / 209.3` | — | **`0.675 (+6.1)` TV in `ancIBD`** | `— / 118` | Pending Stage 3b | `~100–118 cM` real (`uHMM` over-merged) |
| `SB676 × ROQ7` *(Norw × Tàrrega, TV)* | *ATLAS skewed* | `89.3 / 182.4` | — | **`0.775 (+4.3)` TV in `ancIBD`** | `— / 85` | Pending Stage 3b | `~85–89 cM` real (`uHMM` over-merged) |

*(Note on Study 6 reconciliation: [Study 6](../tarrega_erfurt_kinship/06_historical_archival_cross_check/README.md) cited `222.5 cM` in prose for `ROQ2 × ROQ13` from an earlier draft threshold; verified Study 3 `ancIBD >= 8 cM` is `252.63 cM`, verified `uHMM >= 8 cM` is `332.96 cM`, and raw `AADR 2M` implies `352–388 cM`.)*

![Imputation-Free Raw-Genotype Tract Verification and 3-Grave Tàrrega Extended Family Karyogram](figures/fig2_raw_p0_verification_and_roq2_family.png)

![Empirical Unrelated Stratum Background and Stratum-Calibrated Diploid Pedigree Posteriors](figures/fig3_stratum_calibrated_pedigree_posteriors.png)

![Force-Directed Medieval Jewish Genetic Relationship Network](figures/fig4_kinship_network_graph.png)

*(Interactive HTML explorer generated by [`make_network_graph.py`](make_network_graph.py): [`figures/fig4_kinship_network_interactive.html`](figures/fig4_kinship_network_interactive.html).)*

---

## 3. Planned Next Stages (Ready to Start; Full Paper Deferred)

Stages 1–3a (plus Figure 4) ran with zero downloads using local `AADR v66.p1` archives and cached `te32` imputations. Two planned continuation phases remain before scoping a full manuscript (detailed in [`DESIGN.md`](DESIGN.md#5-planned-continuation-stage-3b-raw-bam-validation--stage-4-roman--late-antique-mediterranean---olevant-track)):

1. **Stage 3b — Targeted Raw-BAM Validation & `ROQ12` Imputation (gated on cache check & download approval):**
   - **3b-1 (Discovery + 3-grave pedigree):** `ROQ12` (`FS 164`) + `ROQ2` (`FS 166`) + `ROQ13` (`FS 54`) (`PRJEB107193`, `~1.4 GB` FASTQs) — align and `GLIMPSE2`-impute `ROQ12` (autosomes + `chrX`), test `ROQ12` `chrX` against `ROQ2`/`ROQ13` and shorter (`8–20 cM`) diploid cross-site IBD against Erfurt/Norwich, model the 3-grave Tàrrega pedigree, and run read-level ancient-DNA damage / `IBS0` / male-`chrX` audits.
   - **3b-2 (Forensic hardening):** `I13863.AG.TW`, `I14851.AG`, `I14741.AG.TW`, `I14903.AG` + `I14736.AG`/`ROQ7` (`~1.1–1.4 GB` BAMs) — direct BAM-level damage-stratified pileups and `IBS0` checks on `I13863 × I14851`, `I14741 × I14903`, and the `21.4 cM` cross-site `chrX` link `ROQ7 × I14736`.
   - **3b-3 (Optional Norwich `chrX` check):** Check cached Study 5 files first for Norwich `chrX` (`SB605`/`SB676`/`SB696`); keep `SB604.SG` (`~42 GB` BAM) deferred unless explicitly requested.
2. **Stage 4 — Roman, Late Antique, & Early Medieval Mediterranean / `-oLevant` Track:**
   - **4a (Zero-download, already extracted in `work/`):** All-vs-all within-era kinship (`R_dc` + `pHMM` + `ATLAS` `G/C`-skew audit) and ancestry-space profiling across the `1,983` Classical/Roman/Late Antique (`500 BCE–500 CE`) plus Early Medieval (`501–850 CE`) Mediterranean and `-oLevant` genomes in `outputs/historical_roster.tsv` (including all `27` European `-oLevant` outliers, `13` ~700–725 CE Venosa/Basilicata burials, Roman/Late Antique Italy and Iberia, Punic Tunisia [`492–274 BCE`], Lebanon, and Turkey).
   - **4b (Gated diploid imputation & short-IBD cross-era bridge):** Test `6–12 cM` diploid `ancIBD` sharing within Roman/Late Antique European `-oLevant` cohorts and across eras to Norwich/Erfurt/Tàrrega (calibrated against matched non-Jewish controls), after Stage 4a prioritization and explicit download/compute approval.
   - **4c (Non-`AADR` dataset check):** Verify whether any additional public ancient Jewish or Mediterranean burial cohorts outside `AADR v66.p1` (beyond Tàrrega `PRJEB107193`) should be added before Stage 5 manuscript drafting.

---

## 4. Reproducibility & Verification

Run the standalone verification suite locally (`< 2 s`):

```bash
python3 medieval_jewish_kinship/verify.py
```
