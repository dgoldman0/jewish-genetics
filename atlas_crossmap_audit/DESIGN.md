# Study Design — `atlas-catalog-v1` Cross-Map Jewish/Mediterranean Audit & Tàrrega Bridge (`atlas_crossmap_audit`)

## 1. Scientific Questions & Scope

`genetic-pattern-atlas` (`atlas-catalog-v1`, built on `genetic-networks` collection `5b5f6c49...` and the `45`-panel shared historical genotype bundle `merged_45panel`) projects `12,613` multi-cM `ibd_clade` cores across `42/45` networks and all five `GRCh37` source maps onto one `1,243,531`-SNP physical grid (`grch37_1240k_std`), alongside `13,888` `0.5 cM` non-IBD `short_ld` haplotypes fitted on `8,106` non-IBD ancient genomes.

Initial coverage inspection before genotype scoring identified two structural blind spots for medieval Jewish genetics:
1. **Missing Tàrrega rows in the shared bundle:** All `7` registered Tàrrega profiles (`ROQ2`, `ROQ3`, `ROQ4`, `ROQ5`, `ROQ7`, `ROQ12`, `ROQ13` — involved in `37/197` primary and `65/367` exploratory `jewish` links) are absent from the initial `45`-panel shared genotype bundle.
2. **Excluded `review=warning` Erfurt roots:** Eight Erfurt roots (`I13862.AG`, `I13863.AG.TW`, `I13865.AG`, `I14736.AG`, `I14850.AG`, `I14851.AG`, `I14852.AG.TW`, `I14853.AG`) sit inside `merged_45panel` but were excluded from `atlas-catalog-v1` by its `--review-policy catalog` ceiling (`provisional_pass`). Together, these two gaps left `145` Jewish cores (`23` `multi_ge3`, `122` `pair_2`) and `0` multi-copy Jewish cores in `atlas-catalog-v1`.

This study pre-registers four zero-download, read-only audit modules to answer:
- **Module A (Coverage reconciliation):** Quantify exact representation of all `32` medieval Jewish roots, `2` Hvar controls, `197` primary links, and `367` exploratory links across `merged_45panel` and `atlas-catalog-v1` without treating missing rows or `warning` exclusions as negative genetic evidence.
- **Module B (Cross-map Jewish × non-Jewish pattern matching):** Test whether any of the `145` `grch37_jewish_imputed` cores share the same underlying haplotype copy or `0.5 cM` `short_ld` signature with physically overlapping non-Jewish ancient cores (`8,399` core pairs; `627` Mediterranean/Levantine/Caucasus/North African) or individual non-Jewish ancient genomes (`~14.3k` identity-screened `merged_45panel` profiles) on raw unimputed transversions.
- **Module C (Tàrrega + excluded-Erfurt bridge & restored multi-copy hub refit):**
  - **C1:** Score all `11` public Tàrrega profiles (`PRJEB107193`, `roquetes_11_called.npz`: `7` registered + `4` unpaneled `ROQ1/10/11/15`) and the `8` excluded Erfurt profiles against all `145` Jewish cores in `atlas-catalog-v1`, separating known-link positive controls from unlinked/indirect medieval Jewish leads and sparse abstentions.
  - **C2:** Score all `11` Tàrrega profiles directly against all `14,166` non-Jewish cores in `atlas-catalog-v1` (with explicit reporting for Mediterranean, Iberian, Italian, Levantine, and North African panels).
  - **C3:** Re-fit overlapping medieval Jewish hubs (`k >= 4` contributors across `>= 6 cM`, plus `k = 3` flagship hubs `chr14` `I14851 × SB604 × ROQ7` and `chr6` `R3359 × ROQ4 × I13865`) using `genetic_kinship.reconstruction.haplotype.fit_multicopy_cluster` on raw transversions once Tàrrega and the `8` excluded Erfurt profiles are restored, testing which hubs split into competing copies (`n_copies >= 2`, `loco_gain > 0`) and checking sensitivity to `review=warning` profiles.
- **Module D (Gated `short_ld` flanking ablation on held-out Jewish controls):** Measure whether adding `atlas-catalog-v1`'s per-copy gated flanking `short_ld` scores (`max(0, flank_left) + max(0, flank_right)`) improves known-link carrier AUC and recall over core LLR alone across the `15` held-out registered Jewish profiles (`7` Tàrrega + `8` excluded Erfurt), stratified by marker coverage (`n_obs_tv < 200` vs. `>= 200`).

## 2. Inputs, Polarity Verification & Data Boundary

All inputs are strictly public and read-only, supplied via CLI paths (no hardcoded private paths in scripts or committed files) and pinned by byte size and SHA-256 digest in `outputs/inputs.tsv`:
- `genetic-networks` release `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` (`merged.jsonl`, `alternatives/jewish-exploratory.jsonl`, `identities.tsv`, `checksums.tsv`)
- Verified `45`-panel shared genotype bundle (`merge_manifest.tsv` SHA-256 `c8691e68fa17d422c22fa9d8fb837d7513ba1277d013c2606e8c0263f2624d76`: `panel.tsv`, `markers.snp`, `panel.npz`)
- Verified `genetic-pattern-atlas` descriptive catalog `atlas-catalog-v1` (`manifest.json` SHA-256 `006471138d345298aa66dd66017410b30bb26d9c62dd786606aea6766c5a0c77`: five JSONL.gz tables + `profiles.npz`)
- Public Tàrrega `PRJEB107193` single-allele calls (`roquetes_11_called.npz`, `11` individuals × `1,145,078` `AADR v66.p1` autosomal SNPs) and public coordinate/transversion index (`chrom`, `bp37`, `is_tv`, strictly excluding all non-public columns)
- Prior review tables from `network_registry/review/outputs/` (`window_index.tsv`, `cross_panel.tsv`, `rejected.tsv`) and `network_registry/review/search/outputs/indirect.tsv`

**Polarity & identity invariants (enforced at runtime before scoring):**
1. Exact `(chrom, bp)` matching of all `1,145,078` Tàrrega SNPs onto `merged_45panel/markers.snp` (`1,243,531` SNPs).
2. Polarity assertion via public Erfurt anchor `I13864.AG` requiring `>= 99.99%` exact homozygous concordance (`0` flips) between the `1,145,078`-SNP public grid and `merged_45panel`.
3. Identity screening via `genetic_network.identity.Registry` (`5b5f6c49...`) excluding all `76` held profiles, retired/dropped assays, and duplicate representatives from non-Jewish scoring and reference frequency estimation.

## 3. Scoring Models, Controls & Pre-Registered Decision Thresholds

All genotype scoring uses **raw unimputed transversions only** (the exact marker set of `atlas-catalog-v1`'s `ibd_clade` cores and `short_ld` templates, removing `UDG = minus` deamination artifacts and imputation circularity).

### 3.1 Core scoring (`ibd_clade`)
For each core vertex with saved `(cols, p2_h1, p2_h0, mu)` in `profiles.npz`, let `ll2 = log(p2_h1 / p2_h0)` and `ll0 = log((1 - p2_h1) / (1 - p2_h0))`, with `is_rare = (mu < 0.05) | (mu > 0.95)`. Markers are grouped into consecutive `1 cM` blocks on `grch37_1240k_std` and reduced via `genetic_kinship.reconstruction.haplotype.block_reduce` (`MARKER_CAP = 2.0`, `TEMPER = 0.25`, `BLOCK_CLIP = 6.0`):
- `core_llr = sum(block_llr)` across all blocks in the core.
- `half1_llr`, `half2_llr`: sum of `block_llr` over the first half (`[0, n_blocks//2)`) and second half (`[n_blocks//2, n_blocks)`) of the core blocks, enforcing two-half spatial continuity.
- `n_obs_tv`: count of observed single-allele calls (`dosage in {0, 2}`) in the target inside `cols`. Zero calls record `supported = 0` (explicit abstention).
- **Direct opposing-homozygote (OH) check:** Against each fit contributor of the core (on `merged_45panel` raw transversions), compute `oh_in` (opposing `0` vs `2` calls inside the core divided by shared calls) and `oh_out` (same-chromosome outside-core opposing rate on `markers.snp` transversions), giving `oh_ratio = oh_in / oh_out` (with `best_contrib_oh_ratio` = minimum across fit contributors having `>= 50` shared inside TVs).

### 3.2 Gated flanking `short_ld` score
For each `ibd_clade` vertex, collect incident `flank_short_ld_left` and `flank_short_ld_right` edges (`effect_size > 0`). For each linked `short_ld` template `(cols, p_ref, seq)` in `profiles.npz`, compute target single-draw log-likelihood ratio against `bg(p_ref)` via `pattern_atlas.models.short_ld.evidence_probs` (requiring `n_obs >= 6` markers in the `0.5 cM` window; `0.0` otherwise), weighted by edge `effect_size`:
- `flank_left = sum(effect_size * max(0, template_llr))` over left edges (mean-normalized per active window so dense flanks do not explode); likewise `flank_right`.
- `flank_gated = max(0.0, flank_left) + max(0.0, flank_right)` (one-sided continuation gating matching `pattern_atlas` `DESIGN.md`).

### 3.3 Pre-registered nomination gates
- **Module B1 (Core-to-core pattern concordance):** Require `>= 50` shared transversion markers between the two cores. Report weighted cosine similarity of `(p2_h1 - mu) / sqrt(mu*(1-mu))`, expected cross-core LLR, and `short_ld` edge overlap (interior & flank). Flag any pair with weighted cosine `>= 0.50` and `>= 100` shared TVs (or `>= 2` shared enriched interior `short_ld` templates with cosine `>= 0.35`) for direct contributor-to-contributor raw-TV inspection.
- **Module B2 (Non-Jewish individual × `145` Jewish cores) & Module C2 (Tàrrega × `14,166` non-Jewish cores):**
  - *Assessable denominator:* `n_obs_tv >= 100` (`>= 40` in each half).
  - *Hotspot filter:* Exclude cores where `> 5` unrelated non-Jewish individuals clear `core_llr >= 12.0` (`half1 > 2.0`, `half2 > 2.0`), recording excluded hotspot cores explicitly in the output audit.
  - *Candidate nomination gate:* `core_llr >= 12.0`, `half1_llr > 2.0`, `half2_llr > 2.0`, `best_contrib_oh_ratio <= 0.70` (`>= 50` shared TVs with best fit contributor), and rank `<= 2` (or top `2%`) among `owning_panel` peers (Module B2) or among `>= 30` Mediterranean/European reference peers (Module C2).
  - *LOCO ancestry check:* For all nominated B2/C2 candidates, verify whether the score stands out above `adaptive_kinship.baselines` LOCO `PC1..PC10` ancestry predictions on the target chromosome.
- **Module C1 (Tàrrega + excluded Erfurt × `145` Jewish cores):**
  - *Positive control class (`known_primary` / `known_exploratory`):* Target has a published `jewish` or `jewish-exploratory` measured link with at least one fit contributor of the core overlapping the core's physical span by `>= 4 cM`.
  - *Unlinked medieval lead gate:* Target has **no** overlapping primary/exploratory link with any fit contributor at that locus; `n_obs_tv >= 80` (`40–79` flagged separately as `sparse_tier`), `core_llr >= 8.0`, `half1_llr > 1.0`, `half2_llr > 1.0`, and `best_contrib_oh_ratio <= 0.65` (`>= 40` shared TVs). All leads are cross-referenced against `network_registry/review/` prior tests and retained as review-only candidates (never auto-promoted to network links).
- **Module C3 (Restored Jewish multi-copy hub refit):**
  - Form maximal overlapping intervals (`>= 6 cM` on `grch37_1240k_std` physical projection, spanning `>= 3` medieval Jewish roots across primary + exploratory links once Tàrrega and the `8` excluded Erfurt profiles are restored; also include the flagship `chr6` Tell Masaikh `R3359 × ROQ4 × I13865` locus).
  - Fit `fit_multicopy_cluster` (using reference `mu`, `var`, `is_rare` estimated strictly on `atlas-catalog-v1`'s `2,026`-person `reference` split, disjoint from all Jewish profiles).
  - Declare a **resolved multi-copy split** only when `n_copies >= 2`, `loco_gain >= 3.0`, and mean between-copy raw TV OH rate exceeds mean within-copy OH rate across all pairs (`>= 50` shared TVs). Run a sensitivity refit excluding `review=warning` profiles wherever `k_clean >= 4`.
- **Module D (Flanking `short_ld` ablation):**
  - Evaluate held-out carrier retrieval AUC (`known_primary` + `known_exploratory` vs. unlinked `(profile, core)` pairs across the `15` held-out registered Jewish profiles) for `core_llr` alone vs. `core_llr + w * flank_gated` (`w in {0.25, 0.5, 1.0}` pre-registered grid, reporting all three without post-hoc selection), overall and stratified by `n_obs_tv < 200` vs. `>= 200`.

## 4. Identifiability Limits & Negative-Evidence Commitments

- A raw transversion match to an `ibd_clade` core indicates local allele similarity to that fitted copy, **not** proven phase continuity or genealogical degree; confirmed copy continuity across mixed modern/ancient carriers belongs to Track 1 (`genetic_kinship.phase_review`).
- Absence of a Tàrrega or non-Jewish match against `atlas-catalog-v1` only covers the `145` Erfurt/Norwich cores currently in `atlas-catalog-v1` (or the `14,166` non-Jewish cores); it cannot exclude sharing at loci absent from the catalog or below its `6 cM` core minimum.
- Every tested denominator (`n_total`, `n_assessable`, `n_sparse`, `n_hotspot_excluded`, `n_passing`, `n_failed`) is reconciled in `outputs/coverage_summary.tsv`. No edits are made to `genetic-networks`, `genetic-pattern-atlas`, or `genetic-network-discovery`.


## 5. Calibrated Threshold Addendum (Post-Control Scale Check)

Evaluating Module D's `21` held-out registered positive controls (`tarrega_registered` + `erfurt_warning` overlapping a `grch37_jewish_imputed` core by `>= 4 cM`) established that under `genetic_kinship.reconstruction.haplotype`'s `TEMPER = 0.25` block reduction and `n_fit = 2..4` contributor shrinkage, genuine IBD carriers yield `core_llr` in `[-2.25, +2.40]` (`median = +0.333`, `Q75 = +1.06`, top true carriers at `+1.43` to `+2.40` ranking `#1` to `#14` out of `~11,000` non-Jewish ancient genomes; `AUC = 0.8154`, rising to `0.8337` with gated flanking `short_ld`). Consequently, the original uncalibrated `core_llr >= 12.0` (B2/C2) and `>= 8.0` (C1) cutoffs had `0/21` (`0%`) positive-control power and cannot support negative inference.

Preserving the original run's outputs untouched, the calibrated addendum (`run_calibrated_screen.py`) adds:
1. **Hvar control separation:** Explicitly tags cores whose fit contributors are solely the two Hvar-Radošević controls (`I33809`, `I33893`, `panel = jewish` non-Jewish controls) separately from Erfurt/Norwich medieval Jewish cores.
2. **Direct contributor-level raw TV verification of all `10` flagged Module B1 core pairs** (computing pairwise inside vs. outside chromosome raw TV opposing-homozygote rates between every Jewish core contributor and every non-Jewish core contributor, plus checking `p2_h1` shift relative to European/Mediterranean `mu` vs. global `mu`).
3. **Empirically calibrated Module B2 (`14,392` non-Jewish × `145` Jewish cores) & Module C2 (`11` Tàrrega × `14,166` non-Jewish cores):**
   - `n_obs_tv >= 100` (`>= 40` per half), `core_llr >= 1.50` (`>= 62nd` percentile of positive-control upper quartile, matching top-`0.1%` non-Jewish tail), `half1_llr > 0.25`, `half2_llr > 0.25`, `best_contrib_oh_ratio <= 0.70` (`>= 50` shared inside TVs, with both halves showing depressed OH: `oh_h1_ratio <= 0.80` and `oh_h2_ratio <= 0.80`), non-hotspot (`<= 5` non-Jewish profiles passing `core_llr >= 1.50 & h1 > 0.25 & h2 > 0.25` on the core), and `owning_panel` / Mediterranean peer rank `<= 2` (or top `1%`).
   - All surviving B2 candidates receive exact `adaptive_kinship.baselines` LOCO `PC1..PC10` distance checks.
4. **Empirically calibrated Module C1 unlinked medieval Jewish leads:** Flag unlinked `(Tàrrega or excluded-Erfurt, Erfurt/Norwich core)` pairs with `n_obs_tv >= 80` (`40–79` tagged `sparse_tier`), `core_llr >= 1.00`, `half1_llr > 0.15`, `half2_llr > 0.15`, `nj_ge / nj_assessable <= 0.005` (top `0.5%` of ~`11,000` non-Jewish ancient genomes), and `best_contrib_oh_ratio <= 0.72` (reporting per-half raw TV OH counts `oh_h1`, `oh_h2` and prior review cross-references).
