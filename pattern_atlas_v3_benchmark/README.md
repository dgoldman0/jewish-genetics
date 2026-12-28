# Pattern-First Benchmark of `atlas-catalog-v3` (`rare_pair` and `local_combination`) Across Diaspora Loci (`pattern_atlas_v3_benchmark`)

**Pre-registered design:** [DESIGN.md](DESIGN.md)  
**Runner script:** [run_v3_benchmark.py](run_v3_benchmark.py)  
**Offline verifier:** `python3 -B verify.py` ([verify.py](verify.py))  
**Companion corrected `short_ld` replay:** [short_ld_atlas_benchmark](../short_ld_atlas_benchmark/README.md)  
**Status:** Complete review-only benchmark of `atlas-catalog-v3` (`genetic-pattern-atlas@a5f86e8`, `pattern_atlas 0.2.0`, `manifest.json` `7cec8bea...`) on strictly public datasets (`14,478`-row Tàrrega-inclusive bundle, `AADR v66.p1`, `GH_272`, `1000G CEU/TSI`, `Bray_467`, `Behar/khazar3`); frozen Studies 10 and 11 and upstream repositories remain untouched.

---

## Takeaway

Evaluating `atlas-catalog-v3`'s two newly populated pattern-first layers—**`7,578` low-frequency allele pairs (`rare_pair`, `MAF 0.0019–0.0300`)** and **`935` mesoscale combinations (`local_combination`, `1.0–2.5 cM`)**—against matched single-SNP and additive-part baselines on identical markers yields a clean architectural separation between **marker-tier value** and **hard conjunction value**:

- **Hard multi-marker conjunctions trailed additive single-SNP likelihoods across regional attribution and general screening:** Single-SNP ridge on the exact unique `rare_pair` markers (`RP_SingleSNP`) beat binary `rare_pair` joint carriage (`RP_Joint`) on **`43 / 48`** ancient regional evaluations (`genome_wide` held-out mean AUC `0.8542` vs. `0.7006`), and matched single SNPs (`LC_SingleSNP`) beat `local_combination` products (`LC_Product`) on **`47 / 48`** evaluations (`0.8988` vs. `0.6393`), while additive constituent `short_ld` parts (`LC_Additive`) beat `LC_Product` on **`39 / 48`** and native `LC_Binary` on **`44 / 48`**.
- **Opening the `< 3%` MAF rare-transversion tier drove a substantial empirical jump in unimputed medieval founder recovery:** Adding `atlas-catalog-v3`'s `rare_pair` marker columns scored as independent single SNPs (`CommonTV + RP_SingleSNP`) raised mean unimputed medieval Jewish African founder recovery across the six verified Study 10 pockets (`P02, P04, P07, P08, P14, P18`) from **`0.8196` to `0.9328`** (`+0.1132` AUC; `P08` `3/3` carriers ranked `#1–#3`, `P14` `2/2` `#1–#2`, `P07` `#1, #3`, `P18` `#4`), and cut cold de novo genome-wide rediscovery median rank from **`79.0 / 729` to `10.0 / 729`** (`6 / 12` verified carrier instances in the top `10` of `729` autosomal 4-Mb bins).
- **`rare_pair` behaves as a low-recall, high-specificity regional tag on `1240K`:** Requiring simultaneous homozygous rare calls at both markers missed `10 / 12` verified medieval carrier instances in cold genome-wide screening (`RarePair_LLR` median rank `456.2 / 729`, AUC `0.4919`), and `98.9–100%` of `rare_pair` vertices are untyped as pairs on commercial modern SNP arrays (`83 / 7,578` on `GH_272`, `21 / 7,578` on `Behar/khazar3`, `0 / 7,578` on `Bray_467`). Yet in the `2 / 12` medieval instances where a `rare_pair` did fire (`SB676` at `P04`, `I14852` at `P07`), `RarePair_SSA_Hits` ranked the verified pocket **`#8 / 729`** and **`#3 / 729`** cold—outperforming single rare SNPs (`#14`, `#11`) and isolating sharply localized ancient source haplotypes (`SB676`: `567 kb` Maghrebi pair carried by `6 / 10` ancient Maghreb vs. `0 / 73` NW Europe and `0 / 157` Punic; `I14852`: six clustered East African pairs, including `6 / 49` East Africa/Swahili vs. `0 / 96` NW Europe and `0 / 229` Punic).

---

## Module 0: Verification, `projections.zip` Parity, and Polarity Gates

All three pre-registered gates passed prior to scoring ([polarity_gates.tsv](outputs/polarity_gates.tsv); input digests and toolkit versions in [inputs.tsv](outputs/inputs.tsv)):

| Gate | Observed | Requirement | Status |
|---|---|---|---|
| `GateV3_0a_AtlasStore_v3_verify` | `atlas-catalog-v3`, `37,080` vertices, `281,176,608` projection cells | `verify_digests=True`, `profile_cols_verified` | PASS |
| `GateV3_0b_ProjectionsZip_Parity` | `0 / 14,283,072` `rare_pair` mismatches; `0.000000` max error across `4,958,304` `short_ld` cells; `0` polarity conflicts across `8,425` unique rare columns | `rp_mm = 0`, `sld_max_err <= 2/65534` | PASS |
| `GateV3_0c_Polarity_and_StudyAnchors` | `I13864.AG` `3,796 / 3,796 = 1.000000` on `rare_pair` TVs; Study 11 `44 / 44`; Study 10 `5,019` AFR SNPs / `20 / 20` pockets; `Khazar3 r_AJ = 0.97883` | `>= 0.995`, `44/44`, `5019/20`, `r_AJ >= 0.97` | PASS |

---

## Benchmarks V3-A0, V3-A1, and V3-A2: Pure Ancient Regional Separation on Full `1240K`

### 1. Specificity census (`V3-A0`, [bench_v3_a0_pattern_census.tsv](outputs/bench_v3_a0_pattern_census.tsv))
On strictly held-out non-`catalog` ancient individuals (`reference + fit` + uncataloged bundle rows):
- **`rare_pair` (`7,578` genome-wide; `606` in `42 / 44` Study 11 windows; `405` in `20 / 20` Study 10 pockets):** Sparse carriage keeps individual-vertex broad AUCs modest (`p90 = 0.529` East Eurasia vs. West Europe; `0.567` SSA vs. NW Europe), while `1,654` pairs show `|SSA − EUR| >= 0.05` (`111 / 405` in Study 10 pockets) and `650` show `|EAS − EUR| >= 0.05` (`55 / 606` in Study 11 windows).
- **`local_combination` (`935` genome-wide; `85` in `28 / 44` Study 11 windows; `45` in `13 / 20` Study 10 pockets):** Individual continuous combination products track broad continental contrasts strongly (`p90` broad AUC `0.858` East Eurasia, `0.770` Afro-Med; `631 / 935` and `544 / 935` at `AUC >= 0.60`), reflecting the macro-regional allele frequencies carried by their constituent `short_ld` windows.

### 2. `rare_pair` vs. matched rare single SNPs (`V3-A1`, [bench_v3_a1_rarepair_separation.tsv](outputs/bench_v3_a1_rarepair_separation.tsv))
Across `48` evaluations (`12` ancient regional pairs × `all_cv` and `non_catalog_heldout` × `target_loci` and `genome_wide`), scoring the exact deduplicated `rare_pair` columns as single SNPs outperformed binary pairwise conjunctions consistently:

| Scope & Split (`n = 12` pairs each) | `RP_Single_Rg` mean AUC | `RP_Joint_Rg` mean AUC | `RP_Combined` mean AUC | `Single > Joint` (Ridge / NB) | `RP_Joint_NB` vs. `RP_SHUF_NB` | Mean `ΔLL` (`Joint` over `Single`) |
|---|---:|---:|---:|---:|---:|---:|
| `target_loci` · `all_cv` | `0.7273` | `0.6424` | `0.7203` | `10 / 12` · `9 / 12` | `0.7376` vs. `0.8075` (`2 / 12`) | `-0.00275` (`3 / 12` pos) |
| `target_loci` · `non_catalog_heldout` | `0.7198` | `0.6031` | `0.7125` | `10 / 12` · `10 / 12` | `0.7109` vs. `0.7818` (`3 / 12`) | `-0.00844` (`2 / 12` pos) |
| `genome_wide` · `all_cv` | `0.8810` | `0.7503` | `0.8720` | `12 / 12` · `11 / 12` | `0.7919` vs. `0.8445` (`3 / 12`) | `-0.00335` (`5 / 12` pos) |
| `genome_wide` · `non_catalog_heldout` | `0.8542` | `0.7006` | `0.8418` | `11 / 12` · `11 / 12` | `0.7415` vs. `0.7983` (`3 / 12`) | `-0.01235` (`3 / 12` pos) |

On held-out `genome_wide` `non_catalog` pairs, `RP_Joint_Rg` beat `RP_Single_Rg` on only `1 / 12` pairs (`MaghrebCanaries vs. PunicGreekMed`: `0.8833` vs. `0.8577`, with negative stacked `ΔLL = -0.00165`), while on `target_loci` held-out pairs one contrast showed positive interaction lift (`MongoliaEast vs. MongoliaWest`: `0.7436` vs. `0.6000`, `Sh = 0.6500`, `ΔLL = +0.09326`), which reversed at genome-wide scale (`0.5795` vs. `0.6692`). On `target_loci`, adding `RP_SingleSNP` or `RP_Joint` to `CommonTV` (`0.8833` `all_cv` / `0.8603` held-out) left broad ancient classification AUC essentially unchanged (`0.8843` / `0.8550` and `0.8826` / `0.8592`), because common transversions already saturate multi-locus ancient regional classification when `303` or `138` full-`1240K` windows are pooled.

### 3. `local_combination` vs. additive constituent parts and single SNPs (`V3-A2`, [bench_v3_a2_localcombo_separation.tsv](outputs/bench_v3_a2_localcombo_separation.tsv))
Across all `48` evaluations, cross-window products and native binary conjunctions trailed both their own additive `short_ld` components and matched single SNPs:

| Scope & Split (`n = 12` pairs each) | `LC_SNP_Rg` | `LC_Additive` | `LC_Binary` | `LC_Product` | `LC_SHUF_Prod` | `SNP > Prod` | `Add > Bin` | Mean `ΔLL` (`Prod` over `Add`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `target_loci` · `all_cv` | `0.8598` | `0.7484` | `0.6060` | `0.6742` | `0.6749` | `12 / 12` | `12 / 12` | `-0.00239` (`1 / 12` pos) |
| `target_loci` · `non_catalog_heldout` | `0.7639` | `0.6942` | `0.5414` | `0.6591` | `0.6239` | `11 / 12` | `12 / 12` | `-0.02771` (`3 / 12` pos) |
| `genome_wide` · `all_cv` | `0.9122` | `0.8162` | `0.7470` | `0.7331` | `0.7487` | `12 / 12` | `12 / 12` | `+0.00163` (`6 / 12` pos) |
| `genome_wide` · `non_catalog_heldout` | `0.8988` | `0.7832` | `0.7310` | `0.6393` | `0.6829` | `12 / 12` | `10 / 12` | `-0.01711` (`3 / 12` pos) |

Across all `48` cells, `LC_SingleSNP` beat `LC_Product` on **`47 / 48`**, `LC_Additive` beat `LC_Product` on **`39 / 48`** and `LC_Binary` on **`44 / 48`**, and `LC_Product` beat independent window-shuffle `LC_SHUFFLE` on `20 / 48`.

---

## Benchmark V3-B: Study 11 East Eurasian Ashkenazi Windows

1. **Broad East Eurasian recovery on modern arrays (`V3-B1`, [bench_v3_b1_broad_recovery.tsv](outputs/bench_v3_b1_broad_recovery.tsv)):** Across the `28` Study 11 windows containing `local_combination` vertices (`84` callable on `GH_272`, `47` on `Bray_467`), `LC_SingleSNP` led cleanly on both `GH_all` (`Z = 4.529`) and reserve `GH_res` (`Z = 4.583`), ahead of `LC_Additive` (`2.890`, `1.798`), `LC_Product` (`2.399`, `0.753`), and `LC_Binary` (`1.720`, `1.271`), with independent window-shuffled `LC_SHUFFLE` (`2.212`, `0.705`) retaining `92–94%` of `LC_Product`. On sparse `Bray_467` (`47` combos), `LC_Additive` (`Z = 1.672`) stayed above `LC_Binary` (`1.153`), `LC_Product` (`1.079`), `LC_SHUFFLE` (`1.079`), and `LC_SingleSNP` (`0.340`).
2. **Full-`1240K` split-half ancient-donor power calibration (`V3-B2`, [bench_v3_b2_splithalf_power.tsv](outputs/bench_v3_b2_splithalf_power.tsv)):** Averaging signed `Z` across the `6` East Eurasian regional comparisons (`20` disjoint site splits × `2` directions, diploid heterozygous donor blend):
   - **`LC_SingleSNP` (`+0.590`)** > **`LC_Additive` (`+0.312`)** > **`RP_SingleSNP` (`+0.228`)** > **`RP_Joint` (`+0.157`)** ≈ `LC_SHUFFLE` (`+0.138`) ≈ `LC_Product` (`+0.130`) > `LC_Binary` (`+0.080`) > `RP_SHUFFLE` (`-0.039`).
   - Both `RP_Joint` and `RP_SingleSNP` showed positive lift over `RP_SHUFFLE` (`+0.157` / `+0.228` vs. `-0.039`), confirming genuine rare-allele regional signal on `1240K`, while single-SNP scoring still exceeded pairwise conjunctions on `4 / 6` comparisons and lagged common-TV single SNPs across all `303` windows (`+0.75` to `+1.41` in [short_ld_atlas_benchmark](../short_ld_atlas_benchmark/README.md)).
3. **Real Ashkenazi attribution (`V3-B3`, [bench_v3_b3_study11_attribution.tsv](outputs/bench_v3_b3_study11_attribution.tsv)):** Across all `36` `GH_all` and `Bray_467` `local_combination` tests, no primary comparison cleared Holm correction (`max |Z| = 2.563`, `p = 0.0195` on `Bray_467` `LC_SingleSNP` `Mongolia_East vs. Mongolia_West 1000 BCE–399 CE`). Study 11's `date_review.tsv` warnings and `LiuFuNatComm2025` confound remain open caveats.

---

## Benchmark V3-C: Study 10 Afro-Mediterranean Pockets & Cold De Novo Rediscovery

### 1. Unimputed medieval Jewish founder-carrier recovery (`V3-C1`, [bench_v3_c1_medieval_founder_recovery.tsv](outputs/bench_v3_c1_medieval_founder_recovery.tsv))
Ranking all `39` unimputed full-`1240K` medieval Jewish primary profiles solely by ancient `SSA_All vs. Medieval_NW_Europe` carriage rates across the six verified medieval African founder pockets (`12` verified `(person, pocket)` instances):

| Model | `P02` (`n=2`) | `P04` (`n=2`) | `P07` (`n=2`) | `P08` (`n=3`) | `P14` (`n=2`) | `P18` (`n=1`) | 6-Pocket Mean AUC |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`CommonTV_Plus_RPSingle`** | `0.8243` | `0.8649` | `0.9865` | **`1.0000`** | **`1.0000`** | `0.9211` | **`0.9328`** |
| `CommonTV_Plus_RPJoint` | `0.8243` | `0.7568` | `0.9865` | `0.9167` | `1.0000` | `0.4474` | `0.8220` |
| `CommonTV_SingleSNP` | `0.8243` | `0.7297` | `0.9730` | `0.9167` | `1.0000` | `0.4737` | `0.8196` |
| **`RP_SingleSNP`** | `0.4865` | `0.7973` | `0.9324` | `0.7685` | `0.7703` | **`1.0000`** | `0.7925` |
| `RP_Joint` | `0.5270` | `0.8649` | `0.8649` | `0.4167` | `0.7973` | `0.3158` | `0.6311` |
| `LC_Binary` (`5/6` pockets) | `0.3784` | `0.6757` | `—` | `0.5972` | `0.6486` | `0.7368` | `0.6073` |
| `LC_Additive` (`5/6` pockets) | `0.6486` | `0.5405` | `—` | `0.4907` | `0.5270` | `0.7632` | `0.5940` |
| `LC_Product` (`5/6` pockets) | `0.7095` | `0.6351` | `—` | `0.4537` | `0.5135` | `0.5000` | `0.5624` |
| `RP_SHUFFLE` | `0.4919` | `0.3365` | `0.4419` | `0.4944` | `0.5149` | `0.4535` | `0.4555` |

### 2. Specific carried `rare_pair` tags in verified medieval burials ([bench_v3_c1_medieval_rarepair_hits.tsv](outputs/bench_v3_c1_medieval_rarepair_hits.tsv))
Across the `12` verified medieval carrier instances, `8` `SSA`-enriched `rare_pair` vertices (`SSA − EUR >= 0.02`) were carried—concentrated in **`SB676` at `P04`** (`2` pairs) and **`I14852` at `P07`** (`6` clustered pairs), with **sharp ancient regional specificity**:

| Pocket & Burial | Vertex ID | Coordinates (`span`) | `n_fit` | `SSA_WCS` | `SSA_East` | `Nubia` | `Maghreb` | `Punic` | `Med_NW_EUR` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `P04` · `SB676` (Norwich) | `vtx_06c9c6d8975f059f` | `chr8:33.999–34.566 Mb` (`567.1 kb`) | `16` | `0 / 14` | `0 / 32` | `0 / 8` | **`6 / 10`** | `0 / 157` | `0 / 73` |
| `P04` · `SB676` (Norwich) | `vtx_85e67ca61a2a5a37` | `chr8:34.566–34.566 Mb` (`<0.1 kb`) | `21` | `0 / 14` | `2 / 20` | `1 / 4` | `2 / 6` | `0 / 129` | `1 / 42` |
| `P07` · `I14852` (Erfurt) | `vtx_3cd58e0c5cd940ba` | `chr3:31.039–31.047 Mb` (`7.7 kb`) | `55` | `0 / 19` | **`6 / 49`** | `0 / 15` | `0 / 12` | `0 / 229` | `0 / 96` |
| `P07` · `I14852` (Erfurt) | `vtx_2add71e06cb504cf` | `chr3:31.028–31.047 Mb` (`19.1 kb`) | `27` | `1 / 17` | `3 / 24` | `0 / 3` | `0 / 11` | `1 / 116` | `0 / 56` |
| `P07` · `I14852` (Erfurt) | `vtx_851d6e6a3a3dbcd5` | `chr3:31.028–31.039 Mb` (`11.4 kb`) | `26` | `0 / 15` | `3 / 23` | `0 / 2` | `0 / 9` | `1 / 117` | `0 / 53` |

`vtx_06c9c6d8975f059f` aligns directly with Study 10's finding that Norwich burial `SB676` carries a distinct North African haplotype at `P04` separate from Erfurt `I13863`, while `I14852`'s `chr3:31.02–31.05 Mb` cluster aligns with an East African/Swahili rare haplotype absent from `0 / 96` NW Europeans and `0 / 229` Punic genomes.

### 3. Afro-Med corridor attribution on modern arrays (`V3-C2`, [bench_v3_c2_afro_corridor.tsv](outputs/bench_v3_c2_afro_corridor.tsv))
Across the `13` pockets carrying `local_combination` vertices (`40` callable combos on `GH_272` and `Behar/khazar3`), `LC_SingleSNP` recovered both raw `SSA vs. EUR` (`GH Z = 2.463`, `p = 0.0056`; `Khazar3 Z = 4.520`) and `Maghreb vs. Punic` (`GH Z = 3.342`, `p = 0.0073`; `Khazar3 Z = 3.686`), whereas `LC_Product` (`+0.050`, `+0.362`) and `LC_Binary` (`-1.040`, `-1.346`) did not recover either contrast on `GH_272`.

### 4. Cold de novo genome-wide pocket rediscovery (`V3-C3`, [bench_v3_c3_cold_genomewide_rediscovery.tsv](outputs/bench_v3_c3_cold_genomewide_rediscovery.tsv))
Ranking all **`729`** non-overlapping `4-Mb` autosomal bins cold for each of the `12` verified medieval carrier instances (zero pocket coordinates provided; scored solely by ancient `SSA_All vs. Medieval_NW_Europe` carriage rates):

| Method (Cold Genome-Wide Scan, `729` 4-Mb Bins) | Median Rank | Mean Genome-Wide AUC | Top-10 Recall | Top-25 Recall | Top-50 Recall |
|---|---:|---:|---:|---:|---:|
| **`CommonTV_Plus_RareSingle_LLR`** | **`10.0 / 729`** | **`0.8831`** | **`6 / 12`** | **`7 / 12`** | **`7 / 12`** |
| `CommonTV_LLR` | `79.0 / 729` | `0.8537` | `5 / 12` | `6 / 12` | `6 / 12` |
| `CommonTV_Plus_RarePair_LLR` | `84.0 / 729` | `0.8447` | `5 / 12` | `6 / 12` | `6 / 12` |
| `RareSingle_SSA_Hits` | `194.8 / 729` | `0.7312` | `3 / 12` | `6 / 12` | `6 / 12` |
| `RareSingle_LLR` | `195.0 / 729` | `0.6596` | `3 / 12` | `6 / 12` | `6 / 12` |
| `ShortLD_v3_Dot` | `249.5 / 729` | `0.6889` | `1 / 12` | `2 / 12` | `3 / 12` |
| `LocalCombo_Product` | `306.8 / 729` | `0.5209` | `0 / 12` | `1 / 12` | `1 / 12` |
| `RarePair_SSA_Hits` | `366.5 / 729` | `0.5798` | `2 / 12` | `2 / 12` | `2 / 12` |
| `LocalCombo_Binary` | `402.8 / 729` | `0.5913` | `0 / 12` | `0 / 12` | `2 / 12` |
| `RarePair_LLR` | `456.2 / 729` | `0.4919` | `1 / 12` | `2 / 12` | `3 / 12` |

Per-instance cold ranks illuminate the mechanism cleanly: on `SB676` (`P04`) and `I14852` (`P07`), `RarePair_SSA_Hits` hit `#8 / 729` and `#3 / 729` cold—ahead of `RareSingle_SSA_Hits` (`#14`, `#11`) and `CommonTV_LLR` (`#336`, `#5`). On the remaining `10 / 12` instances, hard pairwise co-observation missed completely (zero-hit tie at rank `~366`), whereas individual rare SNPs from those same `rare_pair` columns pushed `I14737` (`P08`) from `#140` to **`#8 / 729`** (`RareSingle_SSA_Hits` `#3`), `ROQ7` (`P08`) from `#18` to **`#4 / 729`**, and `I14903` (`P18`) from `#159` to **`#59 / 729`** (`RareSingle_SSA_Hits` `#10`).

---

## Conclusion and Architectural Implications

`atlas-catalog-v3` achieves genuine pattern-first discovery (`0 / 14.28M` projection parity errors, reproducible low-frequency pairs and mesoscale combinations), and our empirical benchmark clarifies exactly **where its current layers help and where they hit an information ceiling**:

1. **Where `atlas-catalog-v3` adds real value today:**
   - **Rare-transversion discovery (`< 3%` MAF):** Identifying `8,425` structured low-frequency transversions provides a strong rare-allele marker layer that lifts unimputed medieval founder recovery from `0.820` to `0.933` (`V3-C1`) and cold genome-wide pocket rediscovery from median rank `79.0` to `10.0 / 729` (`V3-C3`) when scored additively alongside common transversions.
   - **High-specificity confirmatory tags on `1240K`:** Individual `rare_pair` matches carry near-zero European background (`0 / 73` to `0 / 96` in `Med_NW_EUR`) and pinpoint specific source corridors (`SB676` `567 kb` Maghrebi tag at `P04`; `I14852` East African cluster at `P07`) when both alleles are observed.
2. **Where hard conjunctions lose to additive single-SNP likelihoods:**
   - On sparse pseudohaploid ancient genomes carrying heterozygous diaspora tracts, requiring simultaneous homozygous rare draws at both paired sites (`rare_pair`) or simultaneous `> 0.5` posteriors across adjacent lossy `short_ld` windows (`local_combination`) discards `70–90%` of informative single-marker observations, causing `RP_SingleSNP` (`43 / 48`), `LC_SingleSNP` (`47 / 48`), and `LC_Additive` (`39–44 / 48`) to outperform joint pattern indicators across regional attribution and screening.
   - Because `rare_pair` vertices require two `< 3%` MAF transversions, `99%+` cannot be called jointly on modern commercial SNP arrays (`GH_272`, `Bray_467`, `Behar/khazar3`).
3. **Practical path forward:** For regional attribution and founder recovery across `0.5–6 cM` tracts, a pattern-first atlas would gain far more from **soft probabilistic diploid/pseudohaploid haplotype likelihoods** over **both common and rare variants** (preserving single-site evidence when neighboring sites abstain or sample the other chromosome) than from hard binary AND-conjunctions over sparse pairs or lossy `K <= 4` `short_ld` summaries.

---

## Output Inventory

- [outputs/inputs.tsv](outputs/inputs.tsv) — Pinned public input digests (`atlas-catalog-v3/manifest.json` `7cec8bea...`) and toolkit versions (`adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`, `pattern_atlas 0.2.0`)
- [outputs/polarity_gates.tsv](outputs/polarity_gates.tsv) — Module 0 verification, `projections.zip` exact parity (`0 / 14,283,072` mismatches), and polarity gates (`3 / 3 PASS`)
- [outputs/bench_v3_a0_pattern_census.tsv](outputs/bench_v3_a0_pattern_census.tsv) — Genome-wide and target-locus regional specificity census (`catalog` vs. `non_catalog_heldout`)
- [outputs/bench_v3_a1_rarepair_separation.tsv](outputs/bench_v3_a1_rarepair_separation.tsv) — `rare_pair` vs. matched `RP_SingleSNP`, `RP_SHUFFLE`, and `CommonTV` integration across `48` evaluations
- [outputs/bench_v3_a2_localcombo_separation.tsv](outputs/bench_v3_a2_localcombo_separation.tsv) — `local_combination` (`Binary` / `Product`) vs. `LC_Additive`, `LC_SingleSNP`, and window-shuffled `LC_SHUFFLE` across `48` evaluations
- [outputs/bench_v3_b1_broad_recovery.tsv](outputs/bench_v3_b1_broad_recovery.tsv) — Study 11 broad East Eurasian recovery (`GH_all`, `GH_res`, `Bray_467`)
- [outputs/bench_v3_b2_splithalf_power.tsv](outputs/bench_v3_b2_splithalf_power.tsv) — Full-`1240K` split-half ancient-donor power across `6` East Eurasian comparisons
- [outputs/bench_v3_b3_study11_attribution.tsv](outputs/bench_v3_b3_study11_attribution.tsv) — Real Study 11 Ashkenazi attribution on `GH_all` and `Bray_467`
- [outputs/bench_v3_c1_medieval_founder_recovery.tsv](outputs/bench_v3_c1_medieval_founder_recovery.tsv) — Unimputed medieval Jewish founder-carrier recovery across `P02, P04, P07, P08, P14, P18`
- [outputs/bench_v3_c1_medieval_rarepair_hits.tsv](outputs/bench_v3_c1_medieval_rarepair_hits.tsv) — All `8` carried SSA-enriched `rare_pair` vertices among verified medieval carriers with ancient regional carriage rates
- [outputs/bench_v3_c2_afro_corridor.tsv](outputs/bench_v3_c2_afro_corridor.tsv) — Study 10 Afro-Mediterranean corridor attribution on `GH_272` and `Behar/khazar3`
- [outputs/bench_v3_c3_cold_genomewide_rediscovery.tsv](outputs/bench_v3_c3_cold_genomewide_rediscovery.tsv) — Cold de novo genome-wide pocket rediscovery across `729` non-overlapping `4-Mb` autosomal bins
