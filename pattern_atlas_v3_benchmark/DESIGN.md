# Pre-Registered Design: Pattern-First Benchmark of `atlas-catalog-v3` (`rare_pair` and `local_combination`) Across East Eurasian and Afro-Mediterranean Diaspora Loci (`pattern_atlas_v3_benchmark`)

**Repository:** `jewish-genetics` (`pattern_atlas_v3_benchmark/`)  
**Status:** Pre-registered before scoring (blind marker, cohort, and array-overlap audits completed; zero regional affinity or carrier scores computed)  
**Scope:** Strictly public datasets and read-only upstream pins (`genetic-networks` `14,478`-row Tàrrega-inclusive bundle `8baa81f0...`, `genetic-pattern-atlas` `atlas-catalog-v3` `7cec8bea...` / commit `a5f86e8`, `AADR v66.p1`, `GH_272`, `1000G CEU/TSI`, `Bray_467`, `Behar/khazar3`). Read-only evaluation companion to `short_ld_atlas_benchmark` (replayed on `atlas-catalog-v3`'s repaired `short_ld` grids); does not alter frozen Study 10, Study 11, `genetic-networks`, or `genetic-pattern-atlas`.

---

## 1. Scientific Question and Blind Coverage Findings

The `atlas-catalog-v2` evaluation in `short_ld_atlas_benchmark` tested only person-seeded `ibd_clade` cores and common-transversion `0.5 cM` `short_ld` templates (`0.03 <= p_ref <= 0.97`), and was additionally affected by an upstream profile-key collision on `30 / 319` East Eurasian and `6 / 135` Afro-Mediterranean windows. In `genetic-pattern-atlas@a5f86e8` (`atlas-catalog-v3`), Codex repaired all `1,052` collided `short_ld` grids, persisted `281,176,608` local projection cells across all `13,152` descriptive people (`projections.zip`), and populated two genuinely **pattern-first** vertex classes directly from genotypes across all 22 autosomes without requiring prior pairwise IBD links:

1. **`rare_pair` (`7,578` vertices across `8,425` distinct low-frequency transversions; minor allele frequency `0.0019–0.0300`, median `0.0174`; `0 / 769,254` shuffled entrants):** Enters the `< 3%` MAF tail previously excluded from `short_ld`.
2. **`local_combination` (`935` ordered multi-part combinations: `909` `short_ld + short_ld` pairs, `16` `rare_pair + short_ld` pairs, and `10` conditional `short_ld` triples, `4` of which had zero individually passing sub-pairs; `2 / 128,144` shuffled pairs and `0 / 136,012` shuffled triples):** Bridges into the `~1.0–2.5 cM` mesoscale between `0.5 cM` `short_ld` and `>= 6 cM` `ibd_clade`.

### Pre-registered blind marker and array-overlap audit (zero genotypes scored)

Before writing scoring code, we audited physical overlap and marker typing across Study 11 (`44` recurrent East Eurasian `6-cM` Ashkenazi windows), Study 10 (`20` `4-Mb` Afro-Mediterranean pockets `P01–P20`, including `6` verified medieval founder pockets `P02, P04, P07, P08, P14, P18`), full `1240K`, and modern SNP arrays:

| Pattern family | Scope | Vertices | Unique markers / span | Full `1240K` (ancients + 32 medieval burials) | `GH_272` callable | `Bray_467` callable | `Behar/khazar3` callable |
|---|---|---:|---|---:|---:|---:|---:|
| **`rare_pair`** | Genome-wide (22 autosomes) | `7,578` | `8,425` rare TVs (`MAF 0.0019–0.0300`) | `7,578 / 7,578` (`100%`) | `83 / 7,578` (`1.1%`) | `0 / 7,578` (`0.0%`) | `21 / 7,578` (`0.3%`) |
| **`rare_pair`** | Study 11 (`42 / 44` EE windows) | `606` | `681` rare TVs (median `32.0 kb` / `0.013 cM`) | `606 / 606` (`100%`) | `5 / 606` (`0.8%`) | `0 / 606` (`0.0%`) | `2 / 606` (`0.3%`) |
| **`rare_pair`** | Study 10 (`20 / 20` Afro-Med; `6 / 6` verified medieval) | `405` | `418` rare TVs (median `25.4 kb` / `0.013 cM`) | `405 / 405` (`100%`) | `4 / 405` (`1.0%`) | `0 / 405` (`0.0%`) | `1 / 405` (`0.2%`) |
| **`local_combination`** | Genome-wide (22 autosomes) | `935` | median `1.00 cM`, max `2.50 cM` | `935 / 935` (`100%`) | `891 / 935` (`95.3%`) | `544 / 935` (`58.2%`) | `813 / 935` (`87.0%`) |
| **`local_combination`** | Study 11 (`28 / 44` EE windows) | `85` | `85` multi-window combos | `85 / 85` (`100%`) | `84 / 85` (`98.8%`) | `47 / 85` (`55.3%`) | `73 / 85` (`85.9%`) |
| **`local_combination`** | Study 10 (`13 / 20` Afro-Med; `5 / 6` verified medieval) | `45` | `45` multi-window combos | `45 / 45` (`100%`) | `40 / 45` (`88.9%`) | `22 / 45` (`48.9%`) | `40 / 45` (`88.9%`) |

This blind audit dictates a clean, powered evaluation boundary:

- **`rare_pair` is evaluated in its native `1240K` setting** (ancient regional separation, `1240K` split-half heterozygous donor power, unimputed medieval Jewish founder-carrier recovery across `32` burials, and cold genome-wide diaspora-pocket rediscovery), because commercial SNP chips omit `99%+` of low-frequency transversion pairs (`0` typed in `Bray_467`, `<= 5` per target domain in `GH_272`).
- **`local_combination` is evaluated on both full `1240K` ancients and modern diploid arrays** (`GH_272`, `Bray_467`, `Behar/khazar3`), where `49–99%` of overlapping combinations are callable.

**Central hypotheses to test (explicitly unvalidated in `genetic-pattern-atlas/audits/POPULATION.md`):**

1. **Regional attribution:** Do `rare_pair` vertices and `local_combination` vertices improve ancient regional separation (raw and above exact `LOCO_PCA` `PC1..PC10`, strictly out-of-fit on held-out `reference + fit` individuals) relative to **matched single-SNP baselines on the exact same markers** and **additive constituent `short_ld` parts**?
2. **Pure interaction / cross-window LD lift:** Does any advantage survive matched within-fold, `PC1`-stratified **marker shuffling (`RP_SHUFFLE`)** or **independent window shuffling (`LC_SHUFFLE`)** and yield positive incremental out-of-fold log-likelihood (`ΔLL`) when added on top of its constituent single SNPs or additive template parts?
3. **Medieval founder recovery and de novo pocket rediscovery:** Without `GLIMPSE2` imputation, do `atlas-catalog-v3`'s `rare_pair` and `local_combination` vertices recover Study 10's verified medieval Jewish African founder carriers (`P02, P04, P07, P08, P14, P18`)—and rediscover those pockets cold in a genome-wide scan of all `7,578` `rare_pair` and `935` `local_combination` vertices—more accurately than single rare SNPs or common-TV `short_ld` baselines?

---

## 2. Apples-to-Apples Model Families

### Family 1 — `rare_pair` vs. Matched Rare Single SNPs (Exact Same Unique Marker Columns)

Because `5,514 / 7,578` `rare_pair` vertices share markers (`15,341` `overlaps` edges), every single-SNP baseline uses the **deduplicated set of unique marker columns** appearing in the evaluated `rare_pair` vertices (never duplicating shared columns):

| Model ID | Definition | What it isolates |
|---|---|---|
| **`RP_Joint`** | Native `atlas-catalog-v3` binary joint carriage: on pseudohaploid ancients, `(draw_a == req_a) & (draw_b == req_b)` (abstaining if either is missing/het); on diploid heterozygous carriers (split-half power), diploid minor co-carriage `(carry_a & carry_b)` where `carry = (g >= 1)` for `req = 1` and `(g <= 1)` for `req = 0`. Evaluated with both Naive-Bayes LLR (`RP_Joint_NB`) and L2 logistic ridge (`RP_Joint_Ridge`). | Prebuilt `atlas-catalog-v3` low-frequency joint-pair signal |
| **`RP_SingleSNP`** | Exact same unique `rare_pair` marker columns scored independently (`draw == req` for pseudohaploid ancients; `carry` for diploid carriers), evaluated with both `RP_Single_NB` and `RP_Single_Ridge`. | Matched marginal rare-SNP baseline on identical columns |
| **`RP_Combined`** | Joint ridge model `[RP_SingleSNP, RP_Joint]` evaluated out-of-fold. | Exact incremental `ΔLL` and `ΔAUC` of pairwise `rare_pair` interactions on top of constituent rare SNPs |
| **`RP_SHUFFLE`** | `RP_Joint` scored after independently permuting individuals per marker column within `(fold, region, PC1-stratum)` (`10` replicates). | Isolates true pairwise LD co-carriage (`RP_Joint - RP_SHUFFLE`) from marginal rare-SNP frequencies |
| **`CommonTV + RP`** | Out-of-fold ridge combining `short_ld` common TVs (`303` EE / `138` Afro-Med corrected windows) with `RP_SingleSNP` or `RP_Joint`. | Tests whether adding `v3`'s rare-allele layer improves over the common-TV `short_ld` grid |

### Family 2 — `local_combination` vs. Additive Constituent Parts & Matched Single SNPs

| Model ID | Definition | What it isolates |
|---|---|---|
| **`LC_Binary`** | Exact native `atlas-catalog-v3` conjunction from `FORMAT.md`: `all(part_score > 0.5)` when every part is supported (else missing). | Exact published `atlas-catalog-v3` binary combination call |
| **`LC_Product`** | Continuous product $\prod_m w_{i,m}$ of constituent part posteriors (exact 1-copy diploid likelihood on modern arrays; native `project_templates` on ancients). | Continuous multi-window interaction without `0.5` thresholding loss |
| **`LC_Additive`** | Linear additive model over the exact same constituent part posteriors (zero cross-window product/conjunction interaction). | Matched single-window `short_ld` baseline on identical constituent parts |
| **`LC_SingleSNP`** | Independent single-SNP Naive-Bayes / ridge on the exact marker columns of the constituent windows. | Matched single-SNP baseline on identical markers |
| **`LC_Combined`** | Joint ridge model `[LC_Additive, LC_Product]` evaluated out-of-fold. | Exact incremental `ΔLL` of cross-window `1–2 cM` conjunction above additive parts |
| **`LC_SHUFFLE`** | `LC_Product` and `LC_Binary` evaluated after independently shuffling each constituent window's posterior vector across individuals within `(fold, region, PC1-stratum)` (`10` replicates). | Isolates pure cross-window (`1–2 cM`) LD lift while holding every single-window `short_ld` posterior fixed |

---

## 3. Pre-Registered Validation Gates (Module 0 — Run Before Scoring)

1. **`GateV3_0a` (`AtlasStore` verification & toolkit versions):** `AtlasStore.load(..., verify_digests=True, load_profiles=True, load_incidences=True)` passes on `atlas-catalog-v3` (`manifest.json` `7cec8bea...`), enforcing `check_profile_columns` on every `short_ld` and `ibd_clade` profile and `projections.zip` integrity (`281,176,608` cells). Log `pattern_atlas 0.2.0`, `adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`, and input SHA-256 digests in `outputs/inputs.tsv`.
2. **`GateV3_0b` (Exact `projections.zip` parity):** Verify that our vectorized genotype scorer reproduces `100.000%` of native `projections.zip` binary matches and callable masks across all `13,152` descriptive people on all `606` EE and `405` Afro-Med `rare_pair` vertices (plus `100` random global `rare_pair` vertices), and agrees within `<= 2 / 65534` quantization tolerance on `100` sampled `short_ld` vertices.
3. **`GateV3_0c` (Cross-dataset polarity & study anchor integrity):** Verify `I13864.AG` homozygote agreement `>= 99.5%`, `Bray_467` vs. `GH_272` `r >= 0.99`, `Behar/khazar3` `r_EUR >= 0.99` / `r_AJ >= 0.97` / `0` flips, Study 11 `44 / 44` exact carrier counts, and Study 10 `5,019` AFR SNPs / `968` TVs / `20 / 20` pockets. Any gate failure aborts scoring immediately.

---

## 4. Pre-Registered Benchmark Modules

### Benchmark V3-A0 — Genome-Wide & Target-Locus Regional Specificity Census (Native `projections.zip`)
Across all `7,578` `rare_pair` and `935` `local_combination` vertices genome-wide—and separately within Study 11 (`606` `rare_pair`, `85` `local_combination`) and Study 10 (`405` `rare_pair`, `45` `local_combination`)—quantify broad macro-regional enrichment (`EastEurasia vs. WestEurope`, `SSA vs. MedievalNWEurope`) and fine sub-regional specificity after residualizing `LOCO_PCA` `PC1..PC10`, strictly stratified into **`catalog` discovery** vs. **`non_catalog_heldout` (`reference` + `fit` + uncataloged bundle rows)** to measure true out-of-fit generalization.

### Benchmark V3-A1 — `rare_pair` Pure Ancient Regional Separation on Full `1240K`
Across all `12` regional pairs (`6` East Eurasian, `6` Afro-Mediterranean) on both `all_cv` and strictly `non_catalog_heldout` (`5`-fold site-stratified CV), compare `RP_Joint_NB`, `RP_Joint_Ridge`, `RP_Single_NB`, `RP_Single_Ridge`, `RP_Combined`, and `RP_SHUFFLE` on the target-locus `rare_pair` sets (`606` EE / `405` Afro-Med) AND genome-wide (`7,578` `rare_pair` vs. `8,425` unique rare TVs). Also evaluate `CommonTV` vs. `CommonTV + RP_Single` vs. `CommonTV + RP_Joint`. Report raw AUC, incremental `ΔLL` over `LOCO_PCA`, `LOCO_PCA`-residualized AUC, and incremental `ΔLL` of `RP_Joint` added on top of `RP_SingleSNP`.

### Benchmark V3-A2 — `local_combination` Pure Ancient Regional Separation on Full `1240K`
Across the same `12` regional pairs (`all_cv` and `non_catalog_heldout`), evaluate `LC_Binary`, `LC_Product`, `LC_Additive`, `LC_SingleSNP`, `LC_Combined`, and `LC_SHUFFLE` on target-locus combinations (`85` EE / `45` Afro-Med) AND genome-wide (`935` combinations). Directly measure incremental `ΔLL` of `LC_Product` over `LC_Additive` and cross-window LD lift (`LC_Product - LC_SHUFFLE`).

### Benchmark V3-B — Study 11 East Eurasian Ashkenazi Diaspora Attribution
- **V3-B1 (Broad East Eurasian recovery on modern arrays):** Compare `LC_Binary`, `LC_Product`, `LC_Additive`, `LC_SingleSNP`, and `LC_SHUFFLE` on `GH_272` (`84` callable combos), `GH_res`, and `Bray_467` (`47` callable combos) with delete-one-chromosome jackknife SEs.
- **V3-B2 (Full-`1240K` split-half ancient-donor power calibration):** Using the exact `20` disjoint archaeological site splits (`H1` donor blended into heterozygous `1240K` Ashkenazi carriers vs. disjoint `H2` sites; seed `20261228`) across all `6` East Eurasian regional comparisons, compare diploid `RP_Joint` vs. `RP_SingleSNP` vs. `RP_SHUFFLE` (`606` pairs / `681` rare TVs) and diploid `LC_Product` / `LC_Binary` vs. `LC_Additive` vs. `LC_SingleSNP` vs. `LC_SHUFFLE` (`85` combinations).
- **V3-B3 (Real Ashkenazi & medieval Jewish attribution):** Score Study 11's primary and `Mongolia_East` contrasts using `LC_Product` / `LC_Additive` / `LC_SingleSNP` on `GH_272` and `Bray_467`, and evaluate `RP_Joint` / `RP_SingleSNP` / `LC_Product` on full-`1240K` medieval Jewish burials (`Erfurt`, `Norwich`, `Tàrrega`).

### Benchmark V3-C — Study 10 Afro-Mediterranean Ground-Truth Pockets & Cold De Novo Rediscovery
- **V3-C1 (Unimputed medieval Jewish founder-carrier recovery across `P02, P04, P07, P08, P14, P18`):** Rank all `32` unimputed full-`1240K` medieval Jewish burials strictly from ancient `SSA_All vs. Medieval_NW_Europe` frequencies (zero medieval label peeking) using `RP_Joint` (`81` pairs across `6 / 6` pockets), `RP_SingleSNP`, `RP_SHUFFLE`, `LC_Binary` / `LC_Product` (`19` combos across `5 / 6` pockets), `LC_Additive`, `CommonTV_SingleSNP`, `CommonTV + RP_SingleSNP`, and `CommonTV + RP_Joint`. Emit a full per-pocket audit of every `SSA`-enriched `rare_pair` carried by the `11` verified medieval founder carrier instances and its ancient regional distribution (`SSA_WestCentral`, `SSA_East`, `Nubia`, `Maghreb`, `Punic`, `Europe`).
- **V3-C2 (Afro-Med ancient corridor attribution on `GH_272` & `Behar/khazar3`):** Compare `LC_Product` / `LC_Binary` (`40` callable combos across `13` pockets) vs. `LC_Additive`, `LC_SingleSNP`, and `LC_SHUFFLE` across the `6` Afro-Med contrasts (raw and `LOCO_PCA` adjusted).
- **V3-C3 (Cold de novo genome-wide pocket rediscovery on unimputed medieval Jewish burials):** Without supplying `P01–P20` coordinates, rank all `7,578` `rare_pair` vertices (vs. their `8,425` individual rare TVs) and all `935` `local_combination` vertices (vs. all `13,801` `short_ld` templates) genome-wide strictly by ancient `SSA_All vs. Medieval_NW_Europe` carriage excess in `catalog + reference`. For each verified medieval Jewish burial carrying a documented Study 10 pocket (`11` person–pocket instances across `6` pockets), test whether cold top-ranked `rare_pair` or `local_combination` hits enrich inside that burial's verified pocket relative to the rest of the genome—and compare cold pocket-level precision, recall, and `AUC` against individual rare SNPs and single `short_ld` templates.

---

## 5. Pre-Registered Decision Criteria and Caveats

- **Evidence of genuine `rare_pair` value:** `RP_Joint` (or `RP_Combined`) must outperform both matched `RP_SingleSNP` (identical unique rare TVs) and `RP_SHUFFLE` consistently on held-out non-`catalog` ancient individuals (`ΔLL > 0` and positive AUC lift) or improve unimputed medieval founder recovery (`V3-C1` / `V3-C3`) above single rare SNPs.
- **Evidence of genuine `local_combination` value:** `LC_Product` or `LC_Binary` (or `LC_Combined`) must outperform both `LC_Additive` (same constituent templates entered additively) and `LC_SHUFFLE` (independent within-stratum window shuffle) out-of-fit, isolating real cross-window `1–2 cM` haplotype structure.
- **Distinguishing marker-tier gain from pattern-interaction gain:** If `RP_SingleSNP` improves over `CommonTV` while `RP_Joint <= RP_SingleSNP`, the gain reflects the rare-allele MAF tier (`< 3%`) rather than pairwise LD interaction; if `RP_Joint > RP_SingleSNP` and `RP_Joint > RP_SHUFFLE` (or `LC_Product > LC_Additive` and `LC_Product > LC_SHUFFLE`), multi-marker pattern structure adds genuine resolution beyond marginal single SNPs or single windows.
- **Preserved biological caveats:** Study 11's Shandong capture series (`LiuFuNatComm2025` single-publication confound) and `date_review.tsv` warnings remain open caveats. Missing calls or insufficient marker support yield abstentions rather than negative claims.
