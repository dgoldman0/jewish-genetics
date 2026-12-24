# Fifteen-Panel Cross-Panel Lineage and Autosomal Screen from the Medieval Jewish Network

Screening all **30 medieval Jewish roots** (`22` Erfurt, `6` Tàrrega, `2` clean damage-masked Norwich) against every other historical profile across the live fifteen-panel portable collection (`3,693` non-root individuals across `14` external panels plus `149` Jewish-panel-only comparators; **`110,790` possible cross-panel pairs**, **`110,572` scorable**) recovers **zero validated `>= 12 cM` cross-panel autosomal links**, leaving `merged.jsonl` and modern Behar/Bray placement reach unchanged from [Study 15](../15_norwich_modern_screen/README.md). Across the same fifteen-panel union, official tree-projected Y and mitochondrial searches (`genetic-network-lineages --projection`) identify **998 cross-panel pair-system matches** (`225` Y, `773` mtDNA), including **14 rare exact mitochondrial matches** (`<= 10` non-root carriers) and deep single-carrier Y ancestor branches in Roman Italy (`R11109.SG` Isola Sacra `J-Y15222`, `TAQ020.AG` Tarquinia `J-L210`), Punic Carthage (`I35339.TW` `H1bo`), Republican Sicily (`I21850.AG` Palermo `H3w`), and Imperial Rome (`R114.SG` `U1b1`).

The joint outcome draws an empirical boundary around what current public pseudo-haploid archives resolve. Every close medieval Jewish positive control triggered in all 18 partitions (`18/18` on `I14850.AG × I14853.AG` and `I14852.AG.TW × ROQ7`), within-regional `merged.jsonl` controls triggered at `392/412` (`95.15%`), and direct `Adaptive Kinship 0.2.0` segment HMM checks recovered even intermediate medieval founder pairs down to `74.2 cM` (`SB605.SG × SB676.SG`, `18/18` partitions). The absence of validated `>= 12 cM` cross-panel links across `1,611` Early Medieval Carpathian/Danube/Volga-Ural burials (`400–1200 CE`), `748` Roman/Early Medieval Mediterranean burials (`roman_italy`, `roman_balkans`, `roman_anatolia`, `roman_iberia`), `396` Punic/Greek Mediterranean burials, and `149` Jewish-only comparators screened against Norwich reflects both genuine demographic separation from the sampled Avar/Steppe/Migration-period communities and the `30–40`-generation recombination horizon separating Roman-era Mediterranean graves from `1190–1348 CE` Jewish cemeteries. Bridging the Roman–medieval Mediterranean ancestry gap requires intermediate `500–1050 CE` Mediterranean/southern-European Jewish or Levantine-shifted burials and diploid `GLIMPSE2`/`ancIBD` imputation sensitive below `12 cM`.

## Source Integrity and Control Calibration

All `3,723 / 3,723` profiles in the fifteen-panel union (`genetic-networks/current/merged.jsonl`, release `aeec0156`) resolved on disk with zero missing genotypes and zero duplicate `master_id` values (`3,531` `AADR v66.p1` `2M.geno.zst` profiles, `184` Carrión et al. *Cell* 2026 Iberian profiles, `6` Tàrrega `PRJEB107193` profiles, and `2` damage-masked Norwich `PRJEB55223` profiles; full SHA-256 digests in [inputs.tsv](outputs/inputs.tsv)). Pre-scoring Gate 1 checks ([stage2_gate1_source_integrity.tsv](outputs/stage2_gate1_source_integrity.tsv)) recorded:

- **`0` allele polarity flips** across `711,580` Carrión–AADR 2M matched autosomal SNPs, with transversion allele-frequency correlation `r = 0.9718` across `roman_iberia` (`166,421` sites with `>= 10` calls per source).
- **`1,145,078 / 1,145,078`** exact `(chr, bp37)` embedding of damage-masked Norwich and Tàrrega calls onto the `1,243,531`-site AADR 2M grid, yielding `0.9292` (`SB605.SG`) and `0.9184` (`SB676.SG`) transversion concordance against raw AADR Norwich calls and `0.1498` transversion mismatch (`0.8502` if inverted) on the cross-site `I14852.AG.TW × ROQ7` control.

Positive-control sensitivity across all 18 disjoint partitions ([stage2_positive_controls.tsv](outputs/stage2_positive_controls.tsv)):

| Control class | Pair / group | Known `>= 12 cM` total | Partitions triggered | Strict `stable` | Direct HMM `>= 12 cM` coincident | `reg_z` range |
|---|---|---:|---:|---:|---:|---|
| Within-Jewish close | `I14850.AG × I14853.AG` | 169.1 cM (1st deg) | 18 / 18 | 17 / 18* | 18 / 18 | 26.69–34.67 |
| Within-Jewish cross-site | `I14852.AG.TW × ROQ7` | 330.7 cM (2nd deg) | 18 / 18 | 17 / 18* | 18 / 18 | 9.69–13.23 |
| Within-Jewish intermediate | `ROQ13 × ROQ2` | 132.7 cM | 0 / 18 | 3 / 18 | 18 / 18 | 2.67–5.38 |
| Within-Jewish intermediate | `I13863.AG.TW × I14851.AG` | 114.8 cM | 1 / 18 | 0 / 18 | 4 / 18 | 3.00–7.30 |
| Within-Jewish intermediate | `I14741.AG.TW × I14903.AG` | 102.1 cM | 0 / 18 | 0 / 18 | 18 / 18 | 1.62–4.71 |
| Within-Jewish Norwich | `SB605.SG × SB676.SG` | 74.2 cM | 0 / 18 | 0 / 18 | 18 / 18 | 1.26–3.71 |
| Within-regional panels | Top `merged.jsonl` links | `>= 12 cM` | 392 / 412 (95.15%) | 82 / 84 top-5 | — | — |
| Geographic negative control | `pacific × 30` Jewish roots | 0 cM expected | 0 / 3,597 | 0 / 3,597 | 0 / 3,597 | max `z = 1.97` |

*\*In the divergent `pacific` outgroup partition (`120` Remote Oceanian + `30` medieval Jewish primaries), pooled allele-frequency divergence tripped the symmetric `tract_k1 >= 0.15` label on `I14850.AG × I14853.AG` (`z = 26.69`, `3,218.5 cM` coincident HMM) and `I14852.AG.TW × ROQ7` (`z = 9.69`); all 17 non-Pacific partitions yielded strict `stable` on both close controls.*

## Stage 1: Fifteen-Panel Y and mtDNA Lineage Projection

Official tree-projected searches across all 15 panels (`genetic_network.lineages.report` with `context/merged/projection.jsonl`, `context/merged/lineages.jsonl`, and `context/merged/pedigrees.jsonl`) produced **998 cross-panel pair-system matches** (`225` Y across `5` unflagged projected male roots; `773` mtDNA across `16` unflagged projected roots) and **330 unique Tier-C priority pairs** (`94` Y, `237` mtDNA, `1` dual-system pair) cataloged in [stage1_root_lineage_inventory.tsv](outputs/stage1_root_lineage_inventory.tsv), [stage1_cross_panel_lineage_matches.tsv](outputs/stage1_cross_panel_lineage_matches.tsv), and [stage1_tier_c_priority_pairs.tsv](outputs/stage1_tier_c_priority_pairs.tsv).

Notable specific cross-panel uniparental links (highlighting Mediterranean and Early Medieval anchors; a shared branch reflects common descent at the clade's coalescent depth and provides no autosomal kinship date):

| System | Medieval Jewish root | Non-root carrier | Panel | Mean date | Shared node (depth, non-root `n`) | Site |
|---|---|---|---|---:|---|---|
| Y | `I13864.AG` (`J-Y15223`) | `R11109.SG` (`J-Y15222`) | `roman_italy` | 200 CE | `J-Y15222` (`d = 35, n = 1`) | Isola Sacra, Rome |
| Y | `I13864.AG` (`J-Y15223`) | `TAQ020.AG` (`J-L210`) | `roman_italy` | 196 CE | `J-L210` (`d = 27, n = 1`) | Tarquinia, Lazio |
| Y | `I14904.AG` (`R-Y35893`) | `I4356.AG` (`R-Y4362`) | `middle_east` | -1017 CE | `R-Y4362` (`d = 32, n = 1`) | Hasanlu, West Azerbaijan |
| Y + mt | `I14904.AG` (`R-Y35893` / `T1a1b`) | `I15551.AG` (`R-M12149` / `T1a`) | `roman_balkans` | 305 CE | `R-M12149` (`n = 10`) & `T1a` (`n = 8`) | Timacum Minus, Serbia |
| mt | `SB676.SG` (`H3w`) | `I21850.AG` (`H3w`) | `roman_italy` | -46 CE | `H3w` (`d = 13, n = 1`, exact) | Caserma Tukory, Palermo |
| mt | `ROQ13` (`H1bo`) | `I35339.TW` (`H1bo`) | `punic_greek_med` | -325 CE | `H1bo` (`d = 13, n = 1`, exact) | Carthage, Tunis |
| mt | `I14898.AG` (`U1b1`) | `R114.SG` (`U1b1`) | `roman_italy` | 100 CE | `U1b1` (`d = 12, n = 1`, exact) | Via Paisiello, Rome |
| mt | `I13869.AG` (`H11b1`) | `RKF066.AG`, `RKC014.AG` | `carpathian_migration` | 625–725 CE | `H11b1` (`d = 15, n = 2`, exact) | Rákóczifalva, Hungary |
| mt | `I14904.AG` (`T1a1b`) | `A181028.AG`, `LEO011.AG`, `MGS324.AG`, `PCA0216.SG` | `carpathian_migration` | 400–1100 CE | `T1a1b` (`d = 17, n = 6`, exact) | Hungary, Lower Austria, Poland |
| mt | `I14897.AG.TW` (`J1c1`) | `I35949.TW`, `I37250.TW`, `I19799.AG` | `roman_iberia` | 375–450 CE | `J1c1` (`d = 14, n = 10`, exact) | Lucena (Cortijo Coracho) & Tarragona |

## Stage 2: Partitioned Cross-Panel `Adaptive Kinship 0.2.0` Screen

Across all 18 disjoint partitions (`110,572 / 110,790` scorable pairs; `159` `low_overlap`, `59` `damage`, `0` `few_peers`, `0` `unstable_prediction`; `236.1 s` total wall time on `geekom`; [stage2_partition_summary.tsv](outputs/stage2_partition_summary.tsv)):

| Partition | Targets | Cross scored | Tier A (`z>=4.43, r<=0.95`) | Tier B (`z>=3.5, z_tv>=2`) | Tier C lineage | Direct HMM `>=12 cM` coinc. | Validated `>=12 cM` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `carpathian_000_599` | 142 | 4,260 | 0 | 0 | 8 | 0 | 0 |
| `carpathian_600_724` | 422 | 12,660 | 0 | 0 | 30 | 0 | 0 |
| `carpathian_725_749` | 487 | 14,609 | 0 | 0 | 44 | 0 | 0 |
| `carpathian_750_849` | 214 | 6,420 | 0 | 0 | 7 | 0 | 0 |
| `carpathian_850_1399` | 346 | 10,378 | 0 | 0 | 17 | 0 | 0 |
| `iron_age_kazakhstan` | 86 | 2,574 | 0 | 0 | 4 | 0 | 0 |
| `jewish_only_comparators` | 149 | 4,440 | 0 | 0 | 5 | 0 | 0 |
| `lake_sevan` | 121 | 3,628 | 0 | 0 | 11 | 0 | 0 |
| `mediterranean` | 85 | 2,546 | 0 | 0 | 31 | 0 | 0 |
| `middle_east` | 137 | 4,104 | 0 | 0 | 22 | 0 | 0 |
| `pacific` *(negative control)* | 120 | 3,597 | 0 | 0 | 0 | 0 | 0 |
| `punic_greek_med` | 396 | 11,847 | 0 | 0 | 55 | 0 | 0 |
| `roman_anatolia` | 79 | 2,369 | 0 | 0 | 3 | 0 | 0 |
| `roman_balkans` | 186 | 5,573 | 0 | 0 | 29 | 0 | 0 |
| `roman_iberia` | 296 | 8,803 | 0 | 0 | 27 | 0 | 0 |
| `roman_italy` | 187 | 5,606 | 0 | 0 | 18 | 1 | 0 |
| `silk_road` (`dulan` + `xinjiang`) | 163 | 4,856 | 0 | 0 | 18 | 0 | 0 |
| `xiongnu_mongolia` | 77 | 2,302 | 0 | 0 | 1 | 0 | 0 |
| **Total** | **3,693** | **110,572** | **0** | **0** | **330** | **1** | **0** |

The four pre-registered `jewish-exploratory` `6–12 cM` cross-era benchmarks (`I13869.AG × I12991.AG` Blatné, `I14741.AG.TW × R51.SG` Centocelle, `ROQ3 × R32.SG` Rome, and `I14852.AG.TW × I7833.AG` Marathon) all sat near genome-wide null (`reg_z = -0.56` to `-0.01`) with `0` coincident `>= 12 cM` HMM tracts ([stage2_stability_results.tsv](outputs/stage2_stability_results.tsv)), consistent with their sub-`12 cM` length (`6–9 cM`). Among all `3,693` targets screened directly against Norwich (`SB605.SG`, `SB676.SG`), the highest genome-wide `reg_z` across all 18 partitions was `0.97` (`SB605.SG × I15517.AG`, Viminacium), with zero Tier A or Tier B hits.

## Stage 3: Independent Rejection of `SB676.SG × I21850.AG`

Exactly one cross-panel pair out of `533` stability/HMM runs showed coincident `>= 12 cM` forward-draw all-site and transversion tracts: **`SB676.SG`** (`1190 CE` Norwich, `mtDNA H3w`) × **`I21850.AG`** (`144 BCE–15 CE` Caserma Tukory, Palermo, Sicily, `mtDNA H3w`, `roman_italy`, Tier C) on `chr3:130.93–145.79 cM` (`119.11–133.74 Mb`) and `chr7:9.94–32.58 cM` (`6.07–19.05 Mb`). Three independent Stage 3 audits ([stage3_sb676_i21850_audit.tsv](outputs/stage3_sb676_i21850_audit.tsv)) rejected both windows as single-draw thinning fluctuations:

| Window (GRCh37) | Forced 20-seed priority votes | Unthinned all ratio (`n`) | Reserved TV `check` / `audit` | `roman_italy` peer rank (all / TV) | `SB676.SG` diploid `GP >= 0.99` OH rate | Chromosome background OH rate | Verdict |
|---|---:|---:|---|---|---:|---:|---|
| `chr3:130.93–145.79 cM` (`119.11–133.74 Mb`) | **0 / 20** (density 3/20) | `0.9613` (`2,595`) | `0.8216` / **`1.1035`** | `41/171` / `11/171` | **`7.55%`** (`293/3,883`; TV `6.52%`) | `7.55%` (TV `5.47%`) | `REJECTED_ARTIFACT` |
| `chr7:9.94–32.58 cM` (`6.07–19.05 Mb`) | **0 / 20** (density 6/20) | `0.8793` (`1,966`) | **`1.1289`** / `0.7723` | `2/168` / `6/168` | **`7.46%`** (`231/3,097`; TV `5.57%`) | `7.77%` (TV `5.85%`) | `REJECTED_ARTIFACT` |

Because **zero** cross-panel links passed validation, no new edges enter `merged.jsonl` and public modern Behar/Bray placement stays at its exact [Study 15](../15_norwich_modern_screen/README.md) reach.

## Post-1000 CE Mediterranean Addendum (`31` Unpaneled `AADR v66.p1` Individuals)

Closing the post-`1000 CE` temporal gap past the Roman panel cutoffs, [stage4_post1000_med_addendum.py](stage4_post1000_med_addendum.py) applies the same non-imputed toolkit (`Adaptive Kinship 0.2.0` + `genetic-network-lineages --projection`) to all `34` unpaneled `450–1150 CE` Italy, Spain, Byzantine Anatolian, and Lebanese `AADR v66.p1` `Pass` (`>= 200k` SNPs) rows—deduplicated to **`31` distinct individuals** (`26` absent from the 17-panel release, predominantly `1006–1150 CE` Rome, Tuscany, Apulia, Catalonia, Valencia, Granada, western Anatolia, and Sidon, plus `5` alternate-assay rows of already-paneled individuals; [addendum_post1000_med_roster.tsv](outputs/addendum_post1000_med_roster.tsv)) alongside `136` non-overlapping `450–1150 CE` Mediterranean peers (`197` genomes total):

- **Controls & Gate 1 ([addendum_post1000_med_controls.tsv](outputs/addendum_post1000_med_controls.tsv), [addendum_post1000_med_provenance.tsv](outputs/addendum_post1000_med_provenance.tsv)):** Polarity checks passed (`SB605.SG` `0.9292`, `SB676.SG` `0.9184`, `ROQ7 × I14852` TV mismatch `0.1498`), close medieval Jewish controls triggered (`I14850.AG × I14853.AG` `z = 34.17`, `2,527.9 cM`; `I14852.AG.TW × ROQ7` `z = 12.18`, `344.6 cM`, both `20/20 stable`), direct HMM recovered all four intermediate controls down to Norwich (`SB605.SG × SB676.SG`, `48.1 cM`), and the internal target check recovered the annotated Byzantine sibling pair (`I20140.AG × I20141.AG`, `1100 CE` Stratonikeia, `z = 32.68`, `1,840.0 cM`, `20/20 stable`).
- **Cross-panel autosomal screen (`930` pairs across `30` roots × `31` targets; [addendum_post1000_med_best_per_target.tsv](outputs/addendum_post1000_med_best_per_target.tsv), [addendum_post1000_med_stability_hmm.tsv](outputs/addendum_post1000_med_stability_hmm.tsv)):** Across the `23` UDG-treated targets (`690` pairs), `0/690` triggered (`max reg_z = +1.51` on `I14901.AG × ORD010.SG`; top Norwich `SB605.SG × I7499.AG` at `z = +1.07` and `SB676.SG × R1285.SG` at `z = +1.06`). One forward-draw direct HMM window (`SB676.SG × I8369.TW`, `chr7:15.16–30.10 cM`, `14.94 cM`, `reg_z = 0.50`) collapsed on unthinned markers (`ratio_all = 0.9888` on `4,240` SNPs; `ratio_tv = 1.0071` on `915` TVs; [addendum_post1000_med_raw_audit.tsv](outputs/addendum_post1000_med_raw_audit.tsv)), reproducing the same `SB676.SG` `chr7` thinning artifact rejected in Stage 3. Across the `8` untreated (`ds.minus`) Apulia (`1150 CE`) and Sidon (`1099–1150 CE`) targets (`240` pairs evaluated on transversions), `0/240` reached `reg_z_tv >= 2.5` (`max reg_z_tv = +2.10` on `ROQ5 × SI-38.SG`; top Norwich `SB605.SG × SI-44.SG` at `z_tv = +1.65`) with `0` coincident `>= 8 cM` direct HMM tracts.
- **Lineage projection ([addendum_post1000_med_lineages.tsv](outputs/addendum_post1000_med_lineages.tsv)):** Official tree-projected searches returned `19` compatible ancestral matches (`0` exact `same_branch` matches), led by `SI-44.SG` (`1150 CE` Sidon, `mt = HV1b`, `n17 = 2`, ancestral to Erfurt `I14901.AG` `HV1b2`), `I4532.DG` (`728 CE` Dara, `Y = J-PF5116`, `n17 = 2`), `ETR014.AG` (`1006 CE` Chiusi, `Y = J-Z2331`, `n17 = 11`), and `I7499.AG` (`1050 CE` Granada, `mt = H5`, `n17 = 27`, ancestral to Norwich `SB605.SG` `H5c2`). Together with Stage 2, every `450–1150 CE` Italy, Spain, Byzantine Anatolian, and Lebanese burial in `AADR v66.p1` and `Carrión et al. 2026` (`324` high-coverage rows) has now completed non-imputed toolkit screening with `0` validated autosomal cross-panel links.

## NW Europe, Nordic, and Isolated Eastern-Mediterranean Outlier Addendum (`885` NW/Nordic + `10` Outliers)

Completing non-imputed `AADR v66.p1` screening across northern and western Europe (`450–1350 CE`, `Pass`, `>= 200k` SNPs), [stage5_nw_nordic_outliers_addendum.py](stage5_nw_nordic_outliers_addendum.py) tests (a) all **`885`** distinct unpaneled NW European and Nordic individuals across three regional partitions (`nw_continent`: `326`, `britain_ireland`: `266`, `nordic`: `293`; `15,450` UDG-treated all-site pairs + `11,010` transversion-only `ds.minus` pairs) and (b) an exhaustive `300`-pair `Adaptive Kinship 0.2.0` + direct HMM + `ADMIXTOOLS qpDstat` transversion *f*₄ audit across all **`10`** distinct `450–1350 CE` Rhineland, North Sea, English, and Italian eastern-Mediterranean/Levantine/African outliers ([addendum_nw_outliers_provenance.tsv](outputs/addendum_nw_outliers_provenance.tsv)):

- **Blind medieval Jewish positive controls inside the `885`-person sweep ([addendum_nw885_partition_summary.tsv](outputs/addendum_nw885_partition_summary.tsv), [addendum_nw885_top_and_blind_controls.tsv](outputs/addendum_nw885_top_and_blind_controls.tsv)):** Close built-in controls triggered in all `3/3` partitions. Five unpaneled medieval Jewish burials sat inside the `885`-person slice (`SB604.SG` in Norwich and four moderate-coverage Erfurt burials); the scanner recovered `SB604.SG` blindly against both Norwich roots (`SB676.SG × SB604.SG`: `z = 3.78`, `z_tv = 4.49`, `198.0 cM` across `6` chromosomes; `SB605.SG × SB604.SG`: `z_tv = 2.73`, `171.0 cM` across `2` chromosomes) and Erfurt `I13861.AG` against `I14903.AG` (`17.3 cM` on `chr12`, `GP >= 0.99` TV OH `5.12%` vs `12.98%` background).
- **Non-Jewish NW European & Nordic burials (`880` individuals; [addendum_nw885_hmm_raw_and_diploid_audit.tsv](outputs/addendum_nw885_hmm_raw_and_diploid_audit.tsv), [addendum_nw885_lineages_rare.tsv](outputs/addendum_nw885_lineages_rare.tsv)):** **`0`** triggers across all `3` partitions (`max non-Jewish z = +3.31` on `I14901.AG × KOS001.SG` `700 CE` Koksijde Belgium; `max z_tv = +3.11` on `I14898.AG × VK430.SG` `975 CE` Gotland Sweden; `0 cM` direct HMM on both). Both non-Jewish `ds.minus` TV-HMM windows failed diploid `GP >= 0.99` opposite-homozygote audits against the imputed Erfurt genomes (`I14852.AG.TW × KIL013.AG` `chr6`: `13.32%` TV OH inside vs `13.10%` outside; `I14741.AG.TW × STR205.AG` `chr3`: `10.22%` all-site / `9.14%` TV OH inside vs `10.72%` / `11.18%` outside, interrupted at `136–138 cM` with twelve medieval Jewish genomes and multiple Belgian peers sharing the `chr3:131–143 cM` background dip). Official lineage projection found `5` exact non-Jewish mtDNA matches on widespread European clades (`T1a1b`, `U4a2`) plus two rare ancestral overlaps (`VK474.SG` Gotland `Y = E-L791`, `I11581.AG` Dorset `mt = H5c`), all without autosomal IBD.
- **Exhaustive `300`-pair audit of `10` Rhineland, North Sea, English, and Italian outliers ([addendum_outliers10_summary.tsv](outputs/addendum_outliers10_summary.tsv), [addendum_outliers10_hmm_raw_audit.tsv](outputs/addendum_outliers10_hmm_raw_audit.tsv)):** Including transversion-only scoring for `IND009.AG` (`600 CE` Alt-Inden near Cologne, `-oLevant`, `Z_cline = +1.13`, previously skipped as `ss.minus`), `MDM002.SG`/`MDM006.SG` (`467–492 CE` Friesland `-oEastMed`), `PF28.SG` (`600 CE` Pesaro `-oLevant`), `R60.SG` (`900 CE` Rome `-oAegean`), `SED016.SG` (`750 CE` Norfolk `-oIran`), `EAS003.SG` (`750 CE` Kent `-oAfrica`, Sub-Saharan-shifted at `Z_vs_Euro = -25.05`), and Groningen `GRO001/005/006.TW` (`1000–1050 CE` `-oAfrica1/2`), **`0/300`** pairs triggered (`max z = +1.45`, `max z_tv = +2.12`), and both forward-draw HMM windows (`MDM002.SG × I14736.AG` `chr18`, `GRO005.TW × I14740.SG` `chr17`) failed unthinned transversion audits (`ratio_tv = 0.9718` and `0.9627`).

## Reproduction and Verification

- **Design:** [DESIGN.md](DESIGN.md)
- **Stage 1 (local):** `python3 -B stage1_lineage_projection.py` and `python3 -B prepare_manifest.py`
- **Stage 2 & 3 (`geekom`, `adaptive-kinship 0.2.0`):** `stage2_cross_panel_screen.py` and `stage3_candidate_validation.py`
- **Post-1000 CE Mediterranean addendum (`geekom`, `adaptive-kinship 0.2.0`):** `stage4_post1000_med_addendum.py`
- **NW Europe, Nordic & outlier addendum (`geekom`, `adaptive-kinship 0.2.0` + `qpDstat`):** `stage5_nw_nordic_outliers_addendum.py`
- **Offline verification:** `python3 -B verify.py` (audits all `outputs/*.tsv` tables including both addenda, gate checks, control counts, lineage totals, Stage 3 and Stage 5 diploid rejections, and public-data hygiene).
