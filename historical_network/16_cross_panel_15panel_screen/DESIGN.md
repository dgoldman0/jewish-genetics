# Design: Fifteen-Panel Cross-Panel Lineage and Autosomal Screen from the Medieval Jewish Network

## Scope and Rationale

The live fifteen-panel portable collection (`genetic-networks/current/merged.jsonl`, release `aeec0156`) brings together **3,723 distinct historical profiles, 1,893 linked pairs, and 4,473 measured autosomal intervals** across 15 public panels, including five recently integrated Mediterranean and Early Medieval migration panels (`roman_italy` 187, `roman_balkans` 186, `roman_anatolia` 79, `punic_greek_med` 396, and `carpathian_migration` 1,611 spanning `400–1200 CE`). In the current main union (`merged.jsonl`), zero links connect `jewish` (`381` profiles, `30` medieval roots across Norwich, Erfurt, and Tàrrega) to any of the other 14 panels. Two structural gaps remain untested:

1. Roughly `2,200+` profiles in the five newly added panels lay outside the earlier `381`-person `jewish` comparison roster.
2. The two newly promoted, clean damage-masked Norwich anchors (`SB605.SG` and `SB676.SG`, `1150–1250 CE`) have never been screened against any of the 14 non-Jewish panels or against the `149` `jewish`-only historical comparators.

This study runs an exhaustive, zero-download, public-only cross-panel screen connecting all **30 medieval Jewish roots** (`22` Erfurt, `6` Tàrrega, `2` Norwich) to **all 3,693 non-root historical profiles** across the fifteen-panel union (`110,790` unordered root × target pairs) using our benchmarked toolkit (`genetic_network.lineages`, `adaptive_kinship 0.2.0`, `genetic_kinship 0.2.3`, and `genetic_network placements`).

## Competing Hypotheses

- **H0 (No detectable cross-panel autosomal bridges at pseudo-haploid `>= 12 cM` resolution; lineage sharing restricted to broad Mediterranean/Eurasian clades):** Because 30–40 generations separate Imperial Roman/Late Antique Mediterranean burials (`100–400 CE`) from 1190–1348 CE Norwich, Erfurt, and Tàrrega, most deep shared IBD tracts have recombined below `8–12 cM`. Under H0, unbiased genome-wide/regional `Adaptive Kinship 0.2.0` screening yields zero validated `>= 12 cM` cross-panel links (matching the `pacific` geographic negative control), and cross-panel lineage projection identifies only deep or broadly distributed uniparental clades without concordant autosomal segments.
- **H1 (Detectable Early Medieval or unexpected cross-panel bridges):** Either Early Medieval strata (`500–1200 CE` across `carpathian_migration`, `roman_italy`, `roman_balkans`, `roman_iberia`, `roman_anatolia`, and `middle_east`) preserve intermediate stepping-stone relatives sharing detectable `>= 12 cM` autosomal tracts or strong genome-wide excess sharing with medieval Jewish roots, or an unflagged Levantine/Jewish-shifted burial inside a regional panel shares a reproducible segment or specific downstream Y/mtDNA sub-clade with Norwich, Erfurt, or Tàrrega.

## Frozen Public Inputs (Zero External Downloads)

All `3,723 / 3,723` historical profiles in `genetic-networks/current/merged.jsonl` resolve directly on disk with zero missing genotypes and zero duplicate `master_id`s:

1. **Portable fifteen-panel release (`genetic-networks/current/`):** `merged.jsonl`, `jewish.jsonl`, `alternatives/jewish-exploratory.jsonl`, `membership.tsv`, `identities.tsv`, `context/merged/lineages.jsonl`, `context/merged/projection.jsonl`, `context/merged/pedigrees.jsonl`, and all 15 individual panel and lineage JSONL files.
2. **AADR `v66.p1` 2M compatibility genotypes (`3,531` profiles):** `2M.geno.zst`, `v66.p1_2M_compatibility.aadr.patch.PUB.ind`, and `v66.p1_2M_compatibility.aadr.patch.PUB.snp` (`1,243,531` autosomal SNPs).
3. **Carrión et al. (*Cell* 2026) Roman/Visigothic Iberia genotypes (`184` profiles):** `Roman_Visigoth_Iberia.{geno,ind,snp}` (`711,580` autosomal SNPs matched to AADR 2M with `0` allele polarity flips).
4. **Tàrrega 1348 CE (`PRJEB107193`, `6` root profiles):** `roquetes_11_called.npz` (`ROQ2`, `ROQ3`, `ROQ4`, `ROQ5`, `ROQ7`, `ROQ13` on `1,145,078` 1240k/2M autosomal SNPs embedded onto the exact `1,243,531`-site AADR 2M grid).
5. **Norwich 1190 CE (`PRJEB55223`, `2` clean damage-masked root profiles):** `shared_public/derived_calls/norwich_prjeb55223/norwich_2_clean_2m.npz` (`SB605.SG`, `SB676.SG` on `1,145,078` 1240k/2M autosomal SNPs embedded onto the exact `1,243,531`-site AADR 2M grid; raw AADR Norwich calls retained strictly for Gate 1 allele-polarity auditing).
6. **Study 15 public modern direct-Norwich candidate panels:** `../15_norwich_modern_screen/outputs/{norwich_main_12cm_direct,norwich_exploratory_8cm_direct}.jsonl` (strictly public Behar/Bray modern entries) for Stage 3 placement reach checks if any cross-panel bridge passes validation.

SHA-256 digests and sizes of every input are recorded in `outputs/inputs.tsv`.

## Study Architecture

### Stage 1 — Official Fifteen-Panel Y and mtDNA Lineage Projection (Local)

Run `python3 -B -m genetic_network.lineages` across all 15 panels (`merged.jsonl`, `context/merged/lineages.jsonl`, `--projection context/merged/projection.jsonl`, `--evidence context/merged/pedigrees.jsonl`, and all 15 `--source` definitions) starting from each of the `30` medieval Jewish roots, in both full tree-projected mode and `--labels-only` mode (with full-date and `--backward` classifications retained):

- Record exact branch depth, node specificity (distinguishing basal nodes from specific terminal sub-clades), observation state (`same_branch`, `ancestor`, `descendant`, `same_label`), and date offset for every cross-panel Y and mtDNA match.
- Flag high-specificity cross-panel uniparental pairs (`same_branch` / `descendant` / `same_label` at specific sub-clades, or shared rare clades with `<= 15` carriers across non-Jewish panels) for targeted Stage 2 segment inspection alongside the unbiased autosomal screen.

### Stage 2 — Partitioned Cross-Panel `Adaptive Kinship 0.2.0` Screen (`geekom`)

Because `Adaptive Kinship` pair matrices scale as $O(N^2)$ and cross-fitted background trees perform sharpest within coherent regional/temporal strata, the `3,693` non-root profiles (which have `0` overlap across the 14 non-Jewish panels) are partitioned into **18 strictly disjoint cohorts** (`77 <= M <= 487` targets per cohort), each paired with all **30 medieval Jewish roots** (`107 <= N <= 517` total primaries per partition, keeping the Jewish cluster well above `MIN_SUPPORT` in every partition):

| Partition | Non-root targets | Total primaries (`+30`) | Role |
|---|---:|---:|---|
| `roman_anatolia` | 79 | 109 | Pilot benchmark & EastMed Roman/Byzantine |
| `roman_balkans` | 186 | 216 | Roman/Early Med Balkans & Adriatic |
| `roman_italy` | 187 | 217 | Roman/Late Antique/Early Med Italy |
| `roman_iberia` | 296 | 326 | Roman/Visigothic/Early Med Iberia (AADR + Carrión) |
| `punic_greek_med` | 396 | 426 | Archaic/Classical Mediterranean |
| `mediterranean` | 85 | 115 | Bronze/Iron Age Levant & Mediterranean |
| `middle_east` | 137 | 167 | Ancient/Medieval Middle East & Iran |
| `lake_sevan` | 121 | 151 | South Caucasus / Armenia |
| `jewish_only_comparators` | 149 | 179 | Jewish-panel-only comparators (closes Norwich blind spot) |
| `silk_road` | 163 | 193 | `dulan` (10) + `xinjiang` (153) combined (`>= 12` primaries) |
| `xiongnu_mongolia` | 77 | 107 | Eastern Steppe |
| `iron_age_kazakhstan` | 86 | 116 | Central Steppe |
| `pacific` | 120 | 150 | **Geographic negative control** (Remote Oceania) |
| `carpathian_000_599` | 142 | 172 | Migration Period / Early Avar (`< 600 CE`) |
| `carpathian_600_724` | 422 | 452 | Early/Middle Avar (`600–724 CE`; large-partition pilot) |
| `carpathian_725_749` | 487 | 517 | Late Avar peak (`725–749 CE`) |
| `carpathian_750_849` | 214 | 244 | Late Avar / Carolingian (`750–849 CE`) |
| `carpathian_850_1399` | 346 | 376 | Conquest / Arpadian / High Med (`850–1399 CE`) |
| **Total (disjoint)** | **3,693** | **110,790 cross-panel pairs** | **100.0% of 15-panel non-root profiles** |

In each partition, we run the official `adaptive_kinship 0.2.0` workflow:
1. **3-fold cross-fitted genome-wide screen (`adaptive.cross_fit` + `apply_quality`):** Computes exact `overlap`, `tv`, `ratio`, `ratio_tv`, `z`, `z_tv`, and `status` across all pairs.
2. **Targeted 10-cM regional adjustment (`regional.regional_fit(..., pairs=...)`):** Computes 10-cM regional peer adjustments across all scorable cross-panel pairs (`jewish_root × non_root_target`) plus within-Jewish positive controls in that partition.
3. **Candidate escalation (two explicit tiers + pre-registered benchmarks):**
   - **Tier A (Primary official triggers):** Every cross-panel pair meeting `status == "scored"`, `ratio <= 0.95`, `z >= 4.43`, and `z_tv >= 2.0` (either genome-wide or regionally adjusted).
   - **Tier B (Relaxed cross-panel leads):** Every scorable cross-panel pair meeting `z >= 3.5` and `z_tv >= 2.0` (either genome-wide or regionally adjusted), matching Studies 32/34/36/37.
   - **Tier C (Lineage-prioritized & exploratory benchmarks):** Every scorable cross-panel pair flagged by Stage 1's specific Y/mtDNA branch sharing (`<= 15` non-Jewish carriers or exact terminal/sub-terminal `same_branch`/`descendant` match), PLUS the 4 pre-registered `jewish-exploratory` `6–12 cM` benchmark pairs (`I13869.AG × I12991.AG`, `I14741.AG.TW × R51.SG`, `ROQ3 × R32.SG`, `I14852.AG.TW × I7833.AG`).
4. **Segment HMM and 20-seed stability (`adaptive_kinship.stability`):** Every Tier A, Tier B, Tier C, and within-Jewish positive-control pair is scored with `adaptive_kinship`'s compiled `phmm_chr_v6.c` two-state segment HMM (`forward` draw + 20 `priority` draws + 20 matched `density` controls, checking both `>= 12 cM` standard `stable` calls and recording any `>= 8 cM` provisional intervals in `draws.tsv`/`tracts.tsv`).

### Stage 3 — Independent Validation & Modern Placement Reach

Every cross-panel pair achieving `call in ("segment", "genome", "check_identity")` or `priority_votes >= 11/20` (or `>= 5/20` exploratory votes on a localized `>= 8 cM` tract) undergoes:
1. **22-autosome identity / duplicate-skeleton audit** (confirming no cross-study duplicate burial).
2. **Reserved-marker & transversion window audit** (disjoint Study 10/11 `check + audit` partitions where on the `1,145,078`-site grid, plus `all` vs `tv` mismatch ratios, alt/ref `k1` symmetry, and 6-class substitution check for ancient DNA deamination bias).
3. **`Genetic Kinship 0.2.3` local copy / pairwise check** where multi-carrier loci overlap existing network links.
4. **Modern placement test (`genetic_network placements`):** If any cross-panel link satisfies `>= 12 cM` (main) or strict `8–12 cM` (exploratory) admission criteria, evaluate whether appending it to `merged.jsonl` (and Study 15's Norwich direct-entry panels) extends modern Behar/Bray placement into another regional panel.

## Pre-Registered Validation Gates

- **Gate 1 (Source Integrity & Allele Polarity):** Zero missing IDs (`3,723/3,723` resolved), `0` duplicate `master_id`s, `1,145,078/1,145,078` exact `(chr, bp37)` embedding of Norwich and Tàrrega onto the `1,243,531`-site AADR 2M grid, `0` allele polarity flips on Carrión, `>= 85%` polymorphic transversion concordance between damage-masked `norwich_2_clean_2m.npz` and raw AADR `SB605.SG`/`SB676.SG`, and `>= 99%` transversion concordance on overlapping Erfurt/AADR calls.
- **Gate 2 (Pilot Scaling Verification):** Run `roman_anatolia` (`N = 109`) and `carpathian_600_724` (`N = 452`) first to confirm wall-clock time and peak RAM before running all 18 partitions.
- **Gate 3 (Positive & Negative Controls):** In every one of the 18 partitions, recover the close within-Jewish positive controls (`I14850.AG × I14853.AG` first-degree Erfurt pair and `I14852.AG.TW × ROQ7` cross-site Erfurt–Tàrrega pair) as `trigger == 1` with `stable` segment support (`>= 11/20` priority votes), track intermediate within-Jewish pairs (`ROQ13 × ROQ2` `133 cM`, `I13863.AG.TW × I14851.AG` `115 cM`, `SB605.SG × SB676.SG` `74 cM`) to calibrate empirical sensitivity directly, and verify the `pacific` geographic negative control partition (`3,600` cross-panel pairs) yields `0` validated `>= 12 cM` cross-panel links.
- **Wahlund-safe local HMM visibility:** Alongside unmodified `adaptive_kinship.stability.execute()`, record direct `adaptive_kinship.segment.run_pair_hmm()` + `adaptive_kinship.location.coincident()` `>= 12 cM` all/transversion tracts on every Tier A, Tier B, Tier C, benchmark, and control pair so cross-panel population structure (Wahlund-driven negative genome-wide `k1_alt`/`k1_ref`) cannot conceal a localized `>= 12 cM` segment behind an `asymmetric` genome-wide flag.
- **Gate 4 (Deterministic Reproducibility & Offline Verification):** Record every tool version, implementation digest (`adaptive_kinship/implementation.tsv`), input SHA-256, and compact TSV output, verified offline by `verify.py` and repository `verify_layout.py`.

## Identifiability Bounds

- **Pseudo-haploid `12 cM` floor across deep time:** Across 30–40 generations (`100–400 CE` to `1190–1348 CE`), expected IBD segment lengths shrink below `4–6 cM`; absence of `>= 12 cM` cross-panel links against Imperial Roman panels reflects recombination physics alongside demographic distance.
- **Genome-wide screening sensitivity for isolated single segments:** `Adaptive Kinship` triggers genome-wide on `ratio <= 0.95 & z >= 4.43 & z_tv >= 2.0` (sensitive to multi-segment or `<= ~5th`-degree relatives). A single isolated `8–15 cM` segment (`~0.2–0.4%` of the autosome) typically falls below genome-wide `z = 3.5`; Tier C partially mitigates this blind spot along shared specific Y/mtDNA branches without inflating genome-wide multiple testing across `110,790` pairs.
- **Uniparental branch sharing ≠ recent autosomal kinship:** A shared Y or mtDNA branch indicates common paternal or maternal descent at some point in the clade's coalescent depth (often centuries to millennia earlier) and supplies no autosomal segment or specific pedigree relationship on its own.
- **Reference/capture heterogeneity:** Comparing capture (`.AG`, `.TW`) and shotgun (`.SG`) genomes requires transversion replication and symmetric ref/alt excess sharing (`k1_ref > 0`, `k1_alt > 0`) to exclude ascertainment, reference-bias, and post-mortem deamination artifacts.
