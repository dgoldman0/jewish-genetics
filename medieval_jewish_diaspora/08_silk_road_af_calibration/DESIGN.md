# Pre-Registered Study Design: East-Asian Allele-Frequency Inflation in Ancient-DNA IBD and the Medieval-to-Modern Ashkenazi Silk-Road Stratum (`08_silk_road_af_calibration`)

## Research Question

When an Ashkenazi or medieval Eurasian genome carries a short (`~5–10 cM`) tract of East Asian or Eurasian Steppe local ancestry, scoring ancient-versus-modern or ancient-versus-ancient identity-by-descent (IBD) under a uniform European or Ashkenazi allele-frequency model (`af_EUR` / `af_AJ`) treats common East Asian alleles (`p_EAS >> p_EUR`) as rare shared matches. How large is this allele-frequency inflation across strictly public medieval (`Erfurt`, `Norwich`, `Tàrrega`) and living (`GH_272`, `1000G CEU/TSI`) genomes against out-of-region ancient controls (`Americas`, `East/SE Asia`) and historical Steppe/Avar burials (`Avar`, `Xiongnu`), and what is the unbiased population-level distribution of East Asian local-ancestry founder tracts across `272` public Ashkenazi genomes and `50` medieval Jewish burials?

## Competing Hypotheses

1. **H1 — Quantifiable East-Asian local-ancestry stratum across public Ashkenazi and medieval Erfurt-EU genomes:** In an unbiased genome-wide scan of non-overlapping `6 cM` autosomal windows (excluding `MHC` `chr6:25–35 Mb` and `chr8:7–13 Mb` inversion) using log-likelihood ratio `LLR_EAS_vs_EUR` derived from `n >= 450` public `AADR v66.p1` modern East Asian genomes (`af_EAS`) versus European allele frequencies (`af_EUR`):
   - Public unrelated Ashkenazi controls (`GH_272`, `n = 272`) carry a significantly higher per-genome rate of strong East Asian outlier windows (`LLR_EAS_vs_EUR >= +15` and `>= +20` nats) than matched 1000 Genomes European controls (`CEU + TSI`, `n = 100`) evaluated on the identical `134,042`-SNP LD-pruned grid (`Mann–Whitney p < 0.01`, replicated on transversions).
   - Within 14th-century Erfurt, `Erfurt-EU` burials exhibit higher East-Asian window outlier enrichment than `Erfurt-ME` and 1348 CE `Tàrrega`, and recurrent modern `GH_272` East-Asian founder tracts overlap directly with medieval `Erfurt-EU` outlier intervals.
2. **H2 — Severe `af_EUR` IBD false-positive inflation on strict out-of-region controls and collapse under `af_EAS`:**
   - When the compiled 2-state IBD HMM (`libfast_ibd_hmm.so`) scans public `GH_272` genomes carrying top blind East-Asian outlier windows (and `Erfurt-EU` vs. `Erfurt-ME` burials) against strict zero-kinship ancient negative controls from the pre-contact **Americas** and **East/SE Asia & Oceania** (`800 BCE–1920 CE`, `>= 300k` SNPs) alongside historical **Carpathian Avar** (`500–950 CE`) and **Mongolia Xiongnu** burials:
     - Under `af_EUR` / `af_AJ`, strict zero-kinship Americas and East/SE Asian controls produce frequent false `>= 5.0 cM` IBD spikes (`LLR >= 18`, up to `LLR > 35–50`) concentrated selectively inside each carrier's `LLR_EAS_vs_EUR` outlier windows.
     - Re-scoring the exact same pairs with identical HMM transition and error parameters under `af_EAS` reduces false out-of-region `LLR >= 18` hits by `>= 85%` and drops apparent Avar/Xiongnu spikes sharply toward background, separating shared continental local ancestry from recent biological cousinship.
3. **H3 — Specificity on genuine medieval-to-modern Jewish IBD:** Known medieval Jewish to `GH_272` shared founder segments outside East Asian local-ancestry windows exhibit negative `LLR_EAS_vs_EUR` (West Eurasian background) and retain strong all-SNP and transversion IBD support, confirming that local-ancestry frequency auditing targets mismatched continental tracts without suppressing authentic intra-Eurasian IBD.

## Public Datasets and Inclusion Rules

All datasets are strictly public, cited by accession, and verified via SHA-256 in `outputs/inputs.tsv`:

- **AADR v66.p1 (`2M` compatibility patch, GRCh37, `doi:10.7910/DVN/FFIDCW`):**
  - Modern East Asian allele-frequency reference (`af_EAS`): all `PASS` modern `.DG` individuals in `CHB`, `CHS`, `JPT`, `CDX`, `KHV`, `Han`, and `Japanese` (`n >= 450`), clipped to `[0.005, 0.995]`.
  - Strict zero-kinship out-of-region ancient controls (`800 BCE–1920 CE`, `ASSESSMENT == PASS`, `>= 300,000` 1240k SNPs, deduplicated by `Individual ID`): pre-contact/historical **Americas** (`USA, Canada, Mexico, Peru, Chile, Brazil, Argentina, Belize, Bolivia, Colombia, Ecuador`) and **East/SE Asia & Oceania** (`China, Japan, South Korea, Taiwan, Vietnam, Thailand, Nepal, Indonesia, Philippines, Palau`).
  - Historical Steppe / Silk-Road comparators (same QC thresholds): **Carpathian Basin Avars** (`500–950 CE`) and **Mongolia Xiongnu**.
  - Medieval Jewish burials (`Erfurt` `n = 33`, `Norwich` `n = 6` from `erfurt_norwich_50_aut.npz`, plus `Tàrrega` `n = 11` from `roquetes_11_called.npz`, `PRJEB107193`).
- **Gladstein–Hammer Public Ashkenazi Panel (`GH_272`, `n = 272` unrelated, `232,939` matched SNPs, `134,042` LD-pruned SNPs):** Strictly public `gh_geno` array only.
- **1000 Genomes European Negative Controls (`CEU` `n = 50`, `TSI` `n = 50`):** Strictly public `sim_donors_1kg.npz`, projected onto both the full `1,145,078`-SNP grid (for ancient comparison) and the exact `232,939`-SNP `GH_272` matched grid (for matched modern-vs-modern calibration).

## Statistical Methods, Controls, and Identifiability Bounds

- **Windowed `EAS/EUR` Local-Ancestry Score (`6 cM` non-overlapping autosomal windows, masking `MHC` `chr6:25–35 Mb` and `chr8:7–13 Mb`):**
  - On LD-pruned SNPs (`ld_mask == True`) with `0.005 <= af_EUR, af_EAS <= 0.995`:
    - Diploid genotype log-likelihood (`g in {0, 1, 2}`): `log P(g | p_EAS) - log P(g | p_EUR)` using Hardy–Weinberg genotype probabilities (`(1-p)^2`, `2p(1-p)`, `p^2`) summed across called LD-pruned SNPs in each window.
    - Pseudo-haploid allele log-likelihood (`g in {0, 2}` for ancient burials): `log p_EAS - log p_EUR` for `g == 2` and `log(1 - p_EAS) - log(1 - p_EUR)` for `g == 0`, also replicated on transversions only (`is_tv == True`).
- **IBD HMM Re-Scoring Audit:**
  - Uses the compiled 2-state IBD HMM (`fast_ibd_hmm.c` / `libfast_ibd_hmm.so`, `min_len_cm = 5.0`, `max_gap_mb < 3.0`) on the `134,042`-SNP LD-pruned matched grid (`GH_272` and downsampled `CEU`/`TSI` vs. ancient genomes) and `461,605`-SNP LD-pruned grid (`Erfurt`/`Norwich`/`Tàrrega` vs. ancient genomes).
  - For every focal carrier selected blindly by Experiment A (top `25` `GH_272` individuals ranked strictly by maximum genome-wide `LLR_EAS_vs_EUR`, plus `10` median-`EAS` `GH_272` controls, `15` `CEU`/`TSI` controls, and the `20` highest-coverage `Erfurt-EU` + `Erfurt-ME` burials), scan against a deterministic stratified panel of `300` ancient genomes (`100` Americas + `100` East/SE Asia + `70` Avars + `30` Xiongnu, highest coverage per stratum, seed-free deterministic selection) under BOTH `af_EUR` and `af_EAS`.
  - Report exact segment counts, `LLR` distributions, collapse ratios (`af_EUR -> af_EAS`), fraction of `af_EUR` false positives landing inside `LLR_EAS_vs_EUR >= +10` windows, and transversion replication.
- **Identifiability bound:** A high `LLR_EAS_vs_EUR` window identifies an East Asian-shifted local-ancestry haplotype segment and its carrier frequency across `GH_272` and medieval Erfurt; it does not date the exact century of introgression or uniquely distinguish among Silk-Road, Steppe, Khazar, or Turkic/Mongolic historical intermediaries without direct multi-locus archaic/medieval pedigree sharing.
