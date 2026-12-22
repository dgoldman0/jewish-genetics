# Pre-Registered Study Design: Pre-Slavic Aegean and Anatolian References versus Imperial and Late Antique Rome (`07_aegean_rome_f4`)

## Research Question

Does autosomal ancestry in medieval and living Jewish populations align preferentially with Imperial and Late Antique Rome (`0–600 CE` Lazio) over contemporary Roman and Byzantine Anatolia and the pre-Slavic Aegean once post-medieval Slavic admixture in modern Greece, African/Basal Eurasian outgroup attraction (`Mbuti` vs. `Han`/`Papuan`), geographic subdivision inside Anatolia (western Aegean/Marmara coast versus central/eastern interior), and assay differences (in-solution capture `.AG`/`.TW` versus shotgun `.SG`/`.DG`) are controlled?

## Competing Hypotheses

1. **H1 — Central Mediterranean affinity over interior Roman/Byzantine Anatolia:** Under non-African outgroup `Han` (replicated under `Papuan`), medieval Jewish strata (`Erfurt_ME`, `Erfurt_EU`, `Tarrega_West`, `Tarrega_Iberian`, `Norwich_1190`) and living Western/Mediterranean Jewish populations (`GH_272`, `Behar/Tartu` Ashkenazi, Italian, Sephardic, Moroccan Jewish panels) exhibit positive `f4(Outgroup, Target; Anatolia_Ref, Italy_Imperial_Rome)` against pooled `Anatolia_ImperialRoman` and interior/eastern Anatolian groups (`Central_Eastern_Anatolia_RomanByz`, longitude `>= 30.5°E`), reaching `Z >= +3.0` on all sites and `Z >= +2.0` on transversions while preserving direction under assay-matched shotgun-only (`SG` vs. `SG`) and capture-only (`AG` vs. `AG`) reference contrasts.
2. **H2 — Coastal Aegean / Classical Greek and western Anatolian equivalence boundary:** Against western Aegean/Marmara Roman–Byzantine burials (`West_Aegean_Anatolia_RomanByz`, longitude `< 30.5°E`), Classical Greek colonists (`Aegean_Classical_Greek`), and Late Bronze Age Aegean (`Aegean_LBA_Mycenaean`), the contrast against `Italy_Imperial_Rome` either narrows to statistical equivalence (`|Z| < 3.0` on transversions) or clarifies whether Jewish strata distinguish western Aegean/Anatolian Greek profiles from central Italian Imperial profiles.
3. **H3 — Assay and outgroup confounding controls:**
   - **Slavic-shift control:** Modern Greek panels (`GreeceCentr`, `GreeceThessaly`) show significant positive `f4(Han, Russian.DG; PreSlavic_Aegean_Anatolia, Modern_Greek)` (`Z >= +3.0`), documenting why modern Greek populations cannot directly proxy pre-Slavic Aegean ancestry.
   - **Outgroup attraction control:** Replacing `Han` with `Mbuti` or `Yoruba` shifts `f4` statistics involving Levantine or North African groups via Basal Eurasian and Sub-Saharan allele sharing; all primary inferences require agreement across `Han` and `Papuan`.
   - **Direct capture-versus-shotgun assay control:** On identical individuals sequenced by both methods (`Erfurt_EU` paired `I14738/I14740/I14847` `.AG` vs. `.SG`, and `Tarrega_West` / `Tarrega_Iberian` `Twist` capture vs. shotgun `WGS`), direct assay tests `f4(Han, Reference; Target_AG, Target_SG)` measure any library-type attraction. Primary claims survive both paired assay views and assay-matched reference pairs (`Anatolia_ImperialRoman_SG` vs. `Italy_Imperial_Rome_SG`; `Anatolia_ImperialRoman_AG` vs. `Italy_Imperial_Sicily_AG` and `Italy_Basilicata_LateAntiquity_AG`).

## Public Datasets and Inclusion Rules

All datasets are strictly public, cited by accession, and hashed in `outputs/inputs.tsv`:

- **AADR v66.p1 (`2M` compatibility patch, GRCh37, `doi:10.7910/DVN/FFIDCW`):** `1,145,078` unambiguous autosomal SNPs (`~209,767` transversions) intersecting the standard 1240k/2M autosomal panel. Ancient and modern individuals require `ASSESSMENT == PASS`, `>= 100,000` autosomal 1240k SNPs hit, and deduplication by `Master ID` keeping the highest-coverage row (retaining paired `.AG`/`.SG` rows separately for the explicit assay-control test).
- **Tàrrega 1348 CE (`PRJEB107193`, Pallarés-Viña et al. 2026):** `Tarrega_West` (`ROQ1, ROQ4, ROQ5, ROQ7`) and `Tarrega_Iberian` (`ROQ2, ROQ3, ROQ13`, plus kinship-pruned `ROQ2, ROQ3` omitting 4th–5th degree relative `ROQ13`), analyzed separately on merged calls, `Twist` capture (`cap`), and shotgun (`wgs`) calls across the exact `1,145,078`-SNP grid.
- **Erfurt 14th c. (`PRJEB53475` / `PRJEB106907` via AADR v66.p1):** `Erfurt_ME` (`n = 19` full and `12`-person unrelated core), `Erfurt_EU` (`n = 14` capture and `3`-person paired `.AG`/`.SG` replicate set `I14738, I14740, I14847`).
- **Norwich 1190 CE (`PRJEB55223` via AADR v66.p1):** `SB605–SB609` (`n = 5` passing `>= 100k` SNPs, shotgun `.SG`). Known `ATLAS` `G/C`-over-`A/T` skew is flagged; inferences require all-SNP, transversion, and `G/C`-excluded (`no_GC_AT`) consistency.
- **Gladstein–Hammer Public Ashkenazi Panel (`GH_272`, `n = 272` unrelated, `232,939` matched autosomal SNPs):** Scored on the verified allele-aligned `232,939`-SNP overlap (`r > 0.97` allele-frequency check).
- **Behar et al. (2010) / Tartu Public Global and Diaspora Panel (`GSE21478` / `khazar3`, `1,774` samples, `270,898` autosomal SNPs):** Matched by GRCh37 `(chrom, bp)` on unambiguous allele pairs, verified for zero strand flips (`r > 0.99` against AADR `Sardinian`/`Han`/`Palestinian`). Unlabeled `Tartu_GRC_unlabeled` rows are excluded from labeled population contrasts.

## Reference Group Definitions (Pre-Registered)

- **Outgroups:** `Han` (`n = 46`, `.DG`), `Papuan` (`n = 32`, `.DG`), `Mbuti` (`n = 15`, `.DG`), `Yoruba` (`n = 24`, `.DG`).
- **Italian / Central Mediterranean references:**
  - `Italy_Imperial_Rome` (`Italy_Lazio_ImperialRoman_Roman` + `Italy_Lazio_LateAntiquity_ImperialRoman_Roman`, plus pure `.SG` subset)
  - `Italy_LateAntiquity_Rome` (`Italy_Lazio_LateAntiquity_Roman`, plus pure `.SG` subset)
  - `Italy_Imperial_Rome_oLevant` (`Italy_Lazio_ImperialRoman_Roman-oLevant`, `.SG`)
  - `Italy_Medieval_Rome` (`Italy_Lazio_Medieval_EarlyModern`, `.SG`)
  - `Italy_Imperial_Sicily` (`Italy_Sicily_ImperialRoman_Sicilia`, `.AG`)
  - `Italy_Basilicata_LateAntiquity` (`Italy_Basilicata_LateAntiquity_Roman`, `.AG`)
  - `Italy_IA_Etruscan` (`Italy_Lazio_IA_c_IA_d_Etruscan` + `Italy_Tuscany_IA_a_IA_b_Etruscan`, `.AG`, plus `Italy_Lazio_IA_Etruscan` `.SG`)
- **Pre-Slavic Aegean & Anatolian references:**
  - `Aegean_LBA_Mycenaean` (`Greece_Crete_LBA`, `Greece_Achaea_LBA`, `Greece_LBA`)
  - `Aegean_Classical_Greek` (`Italy_Sicily_Himera_IA_b_Greek`, `Spain_Classical_Greek`, `Greece_Argolid_Eleutherna_IA`, `Greece_Kastrouli_IA`)
  - `Anatolia_ImperialRoman` (`Turkey_ImperialRoman`, `Turkey_ImperialRoman_Roman`, `Turkey_LateAntiquity_ImperialRoman`, split into `_SG` and `_AG`)
  - `Anatolia_Byzantine_Early` (`Turkey_LateAntiquity_Byzantine`, `Turkey_EarlyMedieval_Byzantine`, split into `_SG` and `_AG`)
  - `Anatolia_Byzantine_Med` (`Turkey_Medieval_Byzantine`, `.AG`)
  - **Geographic Anatolia partition (pre-registered longitude threshold `30.5°E` across Roman/Byzantine Anatolia):**
    - `Anatolia_West_Aegean_RomanByz` (lon `< 30.5°E`: Muğla, Bursa, İznik, Zeytinliada)
    - `Anatolia_CentralEast_RomanByz` (lon `>= 30.5°E`: Gordion, Boğazköy, Samsun, NevalıÇori, Dara, Kilis, Gaziantep, Midyat)
    - Plus capture-only (`_AG`) and shotgun-only (`_SG`) versions of each split where `n >= 3`.
  - `PreSlavic_Aegean_Anatolia_Pool` (`Aegean_Classical_Greek` + `Anatolia_ImperialRoman` + `Anatolia_Byzantine_Early`).
- **Ancillary Mediterranean / Levantine / European anchors:** `Levant_IA_Phoenician`, `Levant_Imperial_Roman`, `Levant_Medieval`, `Tunisia_Punic_Core`, `Iberia_LateAntiq_Christian`, `Russian.DG`, `Spanish.DG`, `Sardinian.DG`, `Palestinian.DG`, `Druze.DG`, `Mozabite.DG`.

## Statistical Estimator, Sensitivity Checks, and Identifiability Bounds

- For every quartet `f4(W, X; Y, Z) = E[(p_W - p_X)(p_Y - p_Z)]`, allele frequencies are pooled across all called alleles per group at each SNP, evaluated on the intersection of finite sites (minimum `10,000` SNPs for all-SNP tests, `2,000` for transversions).
- Standard errors use chromosome-specific `5 cM` weighted block jackknife (`Busing et al. 1999`), reporting `f4`, `SE`, `Z`, `n_snps`, and `n_blocks` for all sites, transversions (`is_tv`), and `no_GC_AT` (excluding `G/C` and `A/T` transversions for Norwich `ATLAS` robustness).
- Leave-one-individual-out jackknife leverage across `Anatolia_ImperialRoman` and `Italy_Imperial_Rome` checks that no single outlier burial drives the `Erfurt_ME` primary contrast. Any individual whose omission shifts `|Z|` by `> 2.0` triggers a documented sensitivity split preserving both the pre-registered pooled estimate and the outlier-excluded estimate alongside per-individual outgroup-affinity diagnostics (`f4_anatolia_individuals.tsv`).
- **Identifiability bound:** Single-SNP `f4` statistics measure relative allele-sharing asymmetry between two reference pools; statistical equivalence (`|Z| < 2`) between two ancient Mediterranean reference pools reflects overlapping allele-frequency profiles and does not distinguish direct descent from shared ancestral Aegean–Levantine–Italian admixture.
