# Design: Norwich-Inclusive Jewish Network Release (`norwich_release`)

## Scope

This release packages the Norwich-inclusive primary (`12 cM`) and expanded exploratory (`8 cM`) Jewish panels from [Study 14](../../historical_network/14_norwich_network/README.md) together with reconciled family evidence, Y and mitochondrial lineage evidence, cohort-disposition leads, and the updated PhyloTree RSRS 17.2 reference tree (`trees.tsv`) for consumption by the portable `genetic-networks` catalog.

Earlier 379-person registry exports in [../family/](../family/README.md) and [../lineages/](../lineages/README.md), together with the pre-Norwich panels archived in `genetic-network-discovery/applications/jewish/update/outputs/`, remain untouched so all prior study verification suites stay reproducible.

## Promoted Panels and Preserved Baselines

- **Primary Jewish panel (`outputs/panels/panel.jsonl`):** `381` historical profiles (`30` medieval roots: `22` Erfurt, `6` Tàrrega, `2` Norwich `SB605.SG` and `SB676.SG`), `1,916` public modern participants, `1,566` frozen modern starting entries, `912` pending proposals, and **`164` measured `>= 12 cM` links across `84` pairs** (`139` pre-Norwich + `25` Norwich links passing `reserved-autosomal-ibd1-v1`).
- **Exploratory Jewish panel (`outputs/panels/exploratory.jsonl`):** Same `381` profiles, modern starts, and proposals, with **`318` measured links across `149` pairs** (`144` Study 10 exploratory + `110` Study 13 calibrated medieval `8–12 cM` + `64` Study 14 Norwich links [`25` at `>= 12 cM` and `39` `clean_strict` `8–12 cM`]).
- **Preserved baselines:** The pre-Norwich `379`-person primary (`139` links) and exploratory (`144` links) panels stay archived under `genetic-networks/releases/da650205...` and `archive/jewish-erfurt-tarrega.jsonl` / `archive/jewish-exploratory-erfurt-tarrega.jsonl`.

## Family, Lineage, and Cohort Lead Rules

1. **Family evidence (`outputs/family/`):** Adds `SB605.SG` (`1050–1250 CE`, F) and `SB676.SG` (`1050–1250 CE`, M) birth ranges from `AADR v66.p1` (`1150–1250 CE`, possible age `0–100`), carries forward all `57` reviewed family arms unchanged (neither `SB605.SG` nor `SB676.SG` has `AADR` `Family relations` entries), and updates `relationships.tsv` so `main_segments` and `exploratory_segments` match the promoted `164`-link and `318`-link panels on every pair.
2. **Lineage evidence (`outputs/lineages/`):** Adds exact `AADR v66.p1` records for `SB605.SG` (`mt = H5c2`, F, `Pass`, unflagged) and `SB676.SG` (`mt = H3w`, M, `Pass`, unflagged; automatic `Y = ..`, manual `Y = SB676_S1_L004` conservatively retained as uncertain and flagged `"Review manual Y annotation SB676_S1_L004"`). Adds a dedicated `norwich` row to `counts.tsv` alongside `jewish`, `erfurt`, `tarrega`, and `comparison`.
3. **Reference tree extension (`outputs/trees.tsv`):** Extends the `37_carpathian_migration` reference tree with the single exact PhyloTree RSRS 17.2 entry `mt H5c2 -> H5c` (depth `15`, verified against `mt.xml` SHA-256 `6f517e79...`); `H3w -> H3` (depth `13`) was already present. Both Norwich maternal labels therefore project into `context/merged/projection.jsonl`.
4. **Norwich cohort leads (`outputs/norwich_leads.tsv`):** Exported to `context/jewish/norwich_leads.tsv` so non-admitted `PRJEB55223` burials remain explicitly documented inside the portable collection:
   - **`SB696.SG` (`sk68`, `0.32x`, M, `mtDNA U6a1b1b`, `Y = T-Y125274`, `hapConX = [0.01,0.028]`, `ASSESSMENT = Questionable`):** retained as a documented research lead pending a separate investigation of its `Questionable` assessment.
   - **`SB604.SG` (`Sk 74`, M, `mtDNA J1c5c1`, `Pass`, `~42 GB` BAM):** kept outstanding for recovery after ENA download throttling.
   - **`SB606.SG` (`Sk 75`) and `SB671.SG` (`sk78`):** published by Brace et al. 2022 as distinct skeletal elements (sisters), whereas [Study 05](../../tarrega_erfurt_kinship/05_norwich_network_dates_diaspora/README.md) (Section 1.2) found the archived `PRJEB55223`/`AADR` genomes are genetically identical to `SB605.SG` across all 22 autosomes (`3,524–3,538 cM` `IBD2`, `0 cM` `IBD0`, TV `p_0` ratio `0.50–0.51`); excluded under the duplicate-skeleton guard.
