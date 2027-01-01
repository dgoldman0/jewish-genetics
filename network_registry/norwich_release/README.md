# Three-Norwich-Root + `ROQ12` Jewish Network Release (`norwich_release`)

This release promotes the three-Norwich-root `12 cM` panel with protocol-matched direct Norwich modern entries from [Study 17](../../historical_network/17_sb604_19panel_screen/README.md) and [Study 18](../../historical_network/18_sb604_19panel_modern_snowball/README.md) alongside Tàrrega burial `ROQ12` (`FS 164 UE 1213`) and its raw-BAM-validated `ROQ12 × ROQ2` family arm from [medieval_jewish_kinship](../../medieval_jewish_kinship/README.md) (`383` historical profiles, `32` medieval roots, `197` measured `>= 12 cM` links across `94` pairs, `1,918` modern starting entries) and its expanded `8 cM` counterpart (`367` measured links across `161` pairs). It exports reconciled family evidence, archive lineage observations with an audited `AADR v66.p1` `Libraries`-token exemption for `SB604.SG` and `SB676.SG`, BAM-derived `YFull` supplemental marker calls for both Norwich males (`SB604.SG` `J-ZS4306*`, `SB676.SG` `E-FGC56002*`), six-genome Norwich cohort leads, and the extended `5,142`-row PhyloTree + YFull reference tree. Earlier 379-person registry exports in [../family/](../family/README.md) and [../lineages/](../lineages/README.md) remain untouched for historical baseline reproduction.

## Release inventory

| Artifact group | Key files | Summary |
|---|---|---|
| Promoted panels | [panel.jsonl](outputs/panels/panel.jsonl), [exploratory.jsonl](outputs/panels/exploratory.jsonl) | `383` people (`+SB604.SG`, `+SB605.SG`, `+SB676.SG`, `+ROQ12`), `32` roots, `1,916` participants, `1,918` protocol-matched modern entries (`1,566` Erfurt/Tàrrega + `352` direct Norwich), `912` proposals; `197` main links (`94` pairs) and `367` exploratory links (`161` pairs); `ROQ12` carries `0` imputed segment links and `0` modern entries |
| Family evidence | [people.tsv](outputs/family/people.tsv), [relationships.tsv](outputs/family/relationships.tsv), [pedigrees.jsonl](outputs/family/pedigrees.jsonl), [exploratory.jsonl](outputs/family/exploratory.jsonl) | `383` roster rows, `32` medieval birth ranges (`+SB604.SG`/`SB605.SG`/`SB676.SG` `1050–1250 CE`, `+ROQ12` `1248–1348 CE`), `58` reviewed family arms (`+ROQ12 × ROQ2` Stage 3b raw-BAM `screen_segment` arm), updated main/exploratory segment counts across every linked or reviewed pair, `31` eastern reviews, and chr3 QED-7 test |
| Archive lineage evidence | [annotations.tsv](outputs/lineages/annotations.tsv), [observations.tsv](outputs/lineages/observations.tsv), [counts.tsv](outputs/lineages/counts.tsv), [connections.tsv](outputs/lineages/connections.tsv), [bindings.tsv](outputs/lineages/bindings.tsv) | `383` verbatim archive/supplement annotations (`584` observations: `SB604.SG` `mt = J1c5c1`, `SB605.SG` `mt = H5c2`, `SB676.SG` `mt = H3w`, `ROQ12` `mt = K1a1b1a` unflagged; `SB604.SG/Y` and `SB676.SG/Y` emit unflagged blank archive placeholders under the `AADR v66.p1`-pinned `Libraries`-token exemption so supplemental BAM Y calls auto-group in Discovery) |
| Supplemental Y calls | [supplemental_lineages.tsv](outputs/lineages/supplemental_lineages.tsv), [sb676_yfull_path.tsv](outputs/lineages/sb676_yfull_path.tsv) | Direct GRCh37 BAM `method = markers` YFull `12.03` calls (`support = supported`, `qc_tier = HIGH`) for `SB604.SG` (`ERR10077611`, basal `J-ZS4306*`, `346` der / `0` anc across 18 steps) and `SB676.SG` (`ERR10077615`, basal `E-FGC56002*`, `317` der / `0` anc across 14 steps) |
| Cohort leads | [norwich_leads.tsv](outputs/norwich_leads.tsv) | Full six-genome `PRJEB55223` audit: `SB604.SG`/`SB605.SG`/`SB676.SG` admitted, `SB696.SG` retained as a documented research lead (`Questionable`), `SB606.SG`/`SB671.SG` excluded from population counts pending [specimen and library reconciliation](../../FINDINGS.md#norwich-analysis-rosters-and-sequence-audits) |
| Reference trees | [trees.tsv](outputs/trees.tsv) | Extends `48_steppe_altai/outputs/trees.tsv` (`5,137` rows) to `5,142` rows with five YFull (`y.json`) nodes for `SB676.SG` (`Y E-PF2025`, `E-PF1974`, `E-PF1987`, `E-PF1952`, `E-FGC56002`) |

## Modern entry diploid caveat

The `352` direct Norwich modern entries (`104` `SB605.SG`, `155` `SB676.SG`, `93` `SB604.SG`) follow the identical population-blind single-allele screening protocol used for the `1,566` Erfurt/Tàrrega entries. In Study 15 and Study 18 3-way `GP >= 0.99` diploid checks, `175 / 320` Bray `BB` entries (`111 / 320` `strong_3way`) and `0 / 32` Behar `AA` entries yielded positive single-copy `LLR_1vs`. Treat single-entry screening matches as candidate starts requiring downstream diploid or dual-carrier corroboration before elevating cross-community inferences.

## Reproduction and verification

Run from `network_registry/norwich_release/`:

```sh
python3 -B build.py \
  --mt-xml ../../../adna-cross-site-kinship/21_lineage_branches/work/refs/mt.xml \
  --y-json ../../../adna-cross-site-kinship/21_lineage_branches/work/refs/y.json
python3 -B verify.py \
  --tool ../../../genetic-network-discovery \
  --mt-xml ../../../adna-cross-site-kinship/21_lineage_branches/work/refs/mt.xml \
  --y-json ../../../adna-cross-site-kinship/21_lineage_branches/work/refs/y.json
```

Pass `--annotation /path/to/v66.p1_1240K.aadr.PUB.anno` to recheck the `SB604.SG`, `SB605.SG`, and `SB676.SG` rows and confirm that the exempted `y_manual` strings appear verbatim in column 45 (`Libraries`) of `AADR v66.p1`.
