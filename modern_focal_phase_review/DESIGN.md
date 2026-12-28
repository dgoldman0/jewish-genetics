# Study Design — Modern-Focal Local Phase & Copy Continuity Review (`modern_focal_phase_review`)

## 1. Scientific Motivation & Methodological Fix

Earlier copy-continuity checks across `jewish-genetics` stalled for three recurring reasons:
1. **Ancient-focal phasing failure (`multi_switch_mimic`):** Placing GLIMPSE2-imputed ancient genomes in focal slot `P0` introduces multiple natural imputation switches per `10 cM`, which single-switch `sumprod` can absorb into spurious boundaries (contributing to `4/5` failed validation gates in `network_registry/review` Study 21 and `3` phase-error / `3` unresolved calls in `jewish_levantine_sharing/chr6_nested`).
2. **Fixed-phase rigidity:** Treating a statistical modern Beagle haplotype as infallible rejects genuine single-copy sharing whenever one Beagle switch occurs inside a `5–10 cM` window (`jewish_founder_populations/06_shared_copies`, `erfurt_chromosome6/18_erfurt_dating`).
3. **Unmodeled opposite-copy bridges:** Custom pairwise or 4-way conflict checks (`tarrega_diaspora_haplotypes`, `converso_ibd_discovery/TOOLKIT_IDEA.md`) omitted competing models where the **modern** participant supplies opposite copies to two other participants or where sharing stops at an interior boundary.

`Genetic Kinship 0.2.6` (`genetic_kinship.phase_review`) provides a factored boundary-vs-phase-switch model (`sumprod` + unconstrained `fhmm`, unified sensitivity sweeps in `0.2.6`) explicitly designed for **modern-focal layouts (`PDS`, `PSS`, `PPS`, `PDDS`)**: placing a **partner-blinded phased modern carrier** in `P0` (`PhasedDiploid`) and supplying ancient genomes strictly as **raw unimputed single-allele calls** (`SingleAllele`, `{-1, 0, 1}`), keeping ancient imputation and switch errors completely out of the likelihood.

## 2. Pre-Registered Target Families & Controls

Every target locus is evaluated under **both** `PhaseReviewConfig()` (`default_uncalibrated`, unthinned, equal 5-class priors) and `study40_replay_config(layout, mode="challenge")` (`study40_replay`), across pooled, transition-only (`ts`), and transversion-only (`tv`) views, plus thinning (`0.01, 0.05, 0.10 cM`) and error (`0.005, 0.01, 0.02, 0.05`) sensitivity sweeps. Whenever `PDDS` yields `background_subgroup` or ambiguous results, it is decomposed into constituent 3-person `PDS`/`PSS` sub-trios.

### Family 1 — Jewish–Levantine `chr6` (`R3359.SG`, `ROQ4`, `I13865.AG` × `B0462`, `B0418`, `B0047`)
- **Inputs:** Partner-blinded Beagle phased refits (`3` independent seeds: `13091`, `14533`, `30919`, excluding all other locus matches) in `chr6_boundary/work/refits/{B0462,B0418,B0047}/`; raw single-allele ancient calls (`raw`, zero imputation) in `chr6_nested/work/observed.npz`; external `1000G EUR` (`503` individuals = `1,006` chromosomes) allele counts `ones`/`zeros` from `chr6_boundary/work/aligned.npz`.
- **Windows:**
  - `chr6_full`: `100,289,626–106,369,045 bp` (includes the opening `114 kb` containing the `6` disputed sites).
  - `chr6_post6`: `100,448,757–106,369,045 bp` (strictly after the `6` disputed sites).
  - `chr6_nested`: `103,486,590–106,350,725 bp` (`3.23 cM` three-way historical overlap).
- **Test matrix:** `PSS` (`(P0, S_ROQ4, S_R3359)`, `(P0, S_ROQ4, S_I13865)`, `(P0, S_I13865, S_R3359)` for `P0 in {B0462, B0418}` across all `3` seeds), `PPS` (`(B0462, B0418, S)` for `S in {ROQ4, R3359, I13865}`), `PDS` (`(B0462, B0418, S)`, `(B0462, B0047, S)`), and `PDDS` (`(B0462, B0418, B0047, S)`).
- **Controls:**
  - *Positive modern control:* `PDS` `(B0462, B0047, B0418_single_draw)` and `PPS` `(B0462, B0418, B0047_single_draw)` on `chr6_post6`.
  - *Negative non-carrier ancient controls:* Replace `R3359` or `ROQ4` with non-carrier Tàrrega `ROQ3` / Erfurt `I13864` (raw calls from `roquetes_11_called.npz` / `merged_45panel`).
  - *Negative non-carrier modern control:* Replace `B0418` with unlinked Bray participants `B0000` / `B0001`.

### Family 2 — Italian–Ashkenazi–Erfurt `chr5` (`I13864.AG`) & `chr15` (`I13865.AG`)
- **Inputs:** `jewish_founder_populations/06_shared_copies/work/chr{5,15}.npz` (`modern`, raw Erfurt `observed`, `bp`, `cm`, `trans`, external `freq`) + partner-blinded Beagle phased runs `run_{5,15}_{0,1}_*.npy` (`3` independent seeds per modern participant).
- **Windows:** Full staged spans (`chr5:146.20–151.95 Mb` [`149.06–158.20 cM`]; `chr15:78.37–88.45 Mb` [`92.95–104.15 cM`]).
- **Test matrix:** `PDS` in both focal orders (`P0=modern0, D=modern1, S=Erfurt` and `P0=modern1, D=modern0, S=Erfurt`) and `PPS` (`P0=modern0, P1=modern1, S=Erfurt`) across all `3` Beagle seeds.
- **Controls:**
  - *Embedded known-truth positive controls:* Synthetic shared-copy carriers `truth[0..4]` paired with their exact partner-blinded Beagle-phased rows `1..5` in `run_{5,15}_{0,1}_*.npy` (testing detection power on the exact same marker grids and Beagle phasing pipeline).
  - *Negative non-carrier ancient controls:* Substitute unlinked Erfurt `I13868.AG` / `I14738.SG` raw single-allele calls on the exact same `chr5`/`chr15` positions.

### Family 3 — Tàrrega–1000G–Behar (`tarrega_diaspora_haplotypes` / `converso_ibd_discovery`)
- **Inputs:** Phased `1000 Genomes Phase 3` BCF (`ALL.chr{1,2,3,7}.biallelic_snps.bcf`, extracting BOTH phased copies `(h0, h1)` of each focal 1000G carrier and exact external allele counts `ones`/`zeros` across all other `1000G` samples excluding the focal carrier); unphased diploid Behar `khazar3` PLINK genotypes (`ItalyJew7`, `Morocco_Jew_14`, plus lowest-conflict Behar references on `chr3`/`chr7`); raw Tàrrega single-allele calls (`roquetes_11_called.npz`, `ROQ2`, `ROQ13`, `ROQ4`, `ROQ3`) and raw `I14739`/`I13870` (`merged_45panel`); `grch37_1240k_std` genetic map (`merged_45panel/markers.snp`).
- **Test matrix (exact coordinates from `tarrega_diaspora_haplotypes/outputs/locus_review.tsv`):**
  - `L1_chr2q37` (`chr2:237,577,306–240,217,116 bp`, `5.05 cM`): `PDDS` `(HG01191, ItalyJew7, Morocco_Jew_14, ROQ2)`, sub-trio `PDS` `(HG01191, ItalyJew7, ROQ2)` and `(HG01191, Morocco_Jew_14, ROQ2)`, plus full-1240k-grid `PSS` `(HG01191, ROQ2, ROQ4)`, `(HG01191, ROQ2, ROQ13)`, and negative control `(HG01191, ItalyJew7, ROQ3)` / `(HG01191, ROQ2, ROQ3)`.
  - `L2a_chr1q31` (`chr1:187,750,000–194,220,000 bp`): `PSS` `(HG01174, ROQ2, ROQ13)` (known 4th–5th degree Tàrrega kin) + negative control `(HG01174, ROQ2, ROQ4)`.
  - `L2b_chr1q31` (`chr1:192,520,000–198,750,000 bp`): `PSS` `(HG01070, ROQ2, ROQ13)`.
  - `L2c_chr1q31` (`chr1:183,802,970–201,078,813 bp`): `PSS` `(HG01311, ROQ4, ROQ2)` and `(HG01311, ROQ4, ROQ3)`.
  - `L3_chr3q11` (`chr3:93,973,213–103,843,936 bp`): `PSS` `(HG01979, ROQ2, I13870)` (testing the `tarrega_diaspora_haplotypes` Erfurt flag) + `(HG01979, ROQ2, ROQ4)`.
  - `L4_chr7q31` (`chr7:122,011,039–130,667,258 bp`): `PSS` `(HG01136, ROQ3, ROQ2)` and `(HG01136, ROQ3, ROQ4)`.

## 3. Polarity & Calibration Decision Rules

1. **Empirical polarity assertion before scoring:** Every cross-dataset alignment (`aligned.npz` vs `observed.npz`, `1000G BCF` vs `roquetes_11_called.npz` vs `khazar3.bed`, `chr5/15` vs `merged_45panel`) verifies exact `(chrom, bp, REF, ALT)` matching and checks known homozygous concordance (`>= 95%` on positive pairs) before running `review_phase`.
2. **Strict outcome classification:**
   - **Resolved single-copy continuous (`continuous_supported`)** or **single-copy with modern phase switch (`phase_switch_supported`):** Requires `eligible == True`, agreement across `default_uncalibrated` and `study40_replay` on `continuous` / `phase_switch`, `sumprod_tv` + `fhmm_tv` favoring shared-copy classes (`P(continuous + phase_switch) >= 0.70` and `nonshared_opposite_bridge_prob < 0.15`), stability across thinning/error sweeps and independent Beagle seeds (`>= 2/3` or `3/3`), and non-`continuous` outcomes on matched negative controls.
   - **Boundary / partial overlap (`boundary_supported`):** `boundary` or `combined` supported across pooled and transversion views with consistent cutpoint location (`map_cm`) across seeds and sensitivity sweeps.
   - **Rejected / opposite-copy / background (`non_common_copy`):** `background_subgroup` (or elevated `nonshared_opposite_bridge_prob >= 0.30`) across pooled and transversion views.
   - **Unresolved (`unresolved` / `competing`):** Insufficient TS/TV markers (`eligible == False`), pooled-vs-TV disagreement, `multi_switch_mimic` unresolved after sub-window inspection, or seed/sensitivity instability.
3. **Negative evidence & scope:** All outputs are review-only (`review_only = True`). No edits are made to `genetic-networks` panels, `tarrega_diaspora_haplotypes` withdrawal notices, or sibling repos. Input byte sizes and SHA-256 checksums are logged in `outputs/inputs.tsv`.

## 4. Audit Addendum (Window & Control Hardening Before Final Interpretation)

Inspection of the first execution caught three accounting bugs and motivated two targeted control additions, all logged prior to final reporting:
1. **`HYPOTHESES` posterior keys:** `genetic_kinship.phase_review.model.HYPOTHESES` names the five classes `continuous`, `phase_error`, `genuine_boundary`, `combined`, `background_subgroup` (not `phase_switch`/`boundary`). Summary extraction is corrected to read `phase_error` and `genuine_boundary` and compute numeric min/max across seeds. Note also that `nonshared_opposite_bridge_prob` is conditional on nonshared (`N`) states (`p_zN_any[n_is_opposite_bridge]`), not unconditional; both `sp_p_bg` / `sp_tv_p_shared` and `nonshared_opposite_bridge_prob` are reported explicitly.
2. **Family 2 (`chr5`/`chr15`) exact core span vs. `±1 Mb` flanks & corrected embedded controls:** `06_shared_copies/work/chr{5,15}.npz` stores `±1 Mb` flanks outside `valid` (`chr5` core `147.19–150.96 Mb` [`150.56–157.18 cM`], `chr15` core `79.35–87.45 Mb` [`94.51–102.86 cM`]). Both the exact `valid` core span (primary continuity test) and the `±1 Mb` padded span (boundary-localization check) are evaluated. Moreover, `truth[k]` in `06_shared_copies` places the single shared copy in row `0`, `Mod0`'s unshared copy in row `1`, `Mod1`'s unshared copy in row `2`, and independent copies in rows `3–4`; therefore, embedded positive controls (`k = 0..14`) pair `P0 = Beagle(truth[k,0]+truth[k,1])`, `D = truth[k,0]+truth[k,2]`, and pseudo-haploid `S ~ Uniform{truth[k,0], truth[k,3]}` masked to observed ancient sites, while embedded opposite-copy bridge negative controls (`k = 0..4`) draw `S ~ Uniform{truth[k,1], truth[k,4]}` (sharing `Mod0`'s *opposite* copy).
3. **Family 1 left flank & Family 3 modern negative controls + raw TV audit:** Added `chr6_wide_99.29_106.37Mb` (including the `1 Mb` left flank where `chr6_boundary` reported excess `ROQ4` vs reduced `R3359` agreement), added non-carrier 1000G `NA12878` negative modern controls on `L1`, `L2a`, `L2b`, and `L3` (plus non-carrier Erfurt `I13864` on `L3`) to verify `PSS` cannot be fooled by ancient-pair sharing (`ROQ2 × ROQ13` or `ROQ2 × I13870`) alone, and added `outputs/f3_raw_diagnostics.tsv` recording direct raw-transversion mismatch rates and `P0` haplotype-copy switch balance across every Family 3 locus.
