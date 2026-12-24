# Three-Norwich-Root Jewish Network Release (`norwich_release`)

This release promotes the three-Norwich-root `12 cM` panel from [Study 17](../../historical_network/17_sb604_19panel_screen/README.md) to the primary Jewish panel (`382` historical profiles, `31` medieval roots including `SB604.SG`, `SB605.SG`, and `SB676.SG`, `197` measured links across `94` pairs, `1,566` frozen modern entries) and its expanded `8 cM` counterpart (`367` measured links across `161` pairs), alongside updated family evidence, archive lineage observations, the BAM-derived `SB604.SG` `YFull` supplemental marker call, six-genome Norwich cohort leads, and the extended PhyloTree + YFull reference tree. Earlier 379-person registry exports in [../family/](../family/README.md) and [../lineages/](../lineages/README.md) remain untouched for historical baseline reproduction, and direct modern Norwich entries stay staged inside [Study 15](../../historical_network/15_norwich_modern_screen/README.md) and [Study 18](../../historical_network/18_sb604_19panel_modern_snowball/README.md).

## Release inventory

| Artifact group | Key files | Summary |
|---|---|---|
| Promoted panels | [panel.jsonl](outputs/panels/panel.jsonl), [exploratory.jsonl](outputs/panels/exploratory.jsonl) | `382` people (`+SB604.SG`, `+SB605.SG`, `+SB676.SG`), `31` roots, `1,916` participants, `1,566` frozen entries, `912` proposals; `197` main links (`94` pairs) and `367` exploratory links (`161` pairs) |
| Family evidence | [people.tsv](outputs/family/people.tsv), [relationships.tsv](outputs/family/relationships.tsv), [pedigrees.jsonl](outputs/family/pedigrees.jsonl), [exploratory.jsonl](outputs/family/exploratory.jsonl) | `382` roster rows, `31` medieval birth ranges (`+SB604.SG`, `+SB605.SG`, `+SB676.SG` `1050–1250 CE`), `57` preserved family arms, updated main/exploratory segment counts across every linked or reviewed pair, `31` eastern reviews, and chr3 QED-7 test |
| Archive lineage evidence | [annotations.tsv](outputs/lineages/annotations.tsv), [observations.tsv](outputs/lineages/observations.tsv), [counts.tsv](outputs/lineages/counts.tsv), [connections.tsv](outputs/lineages/connections.tsv), [bindings.tsv](outputs/lineages/bindings.tsv) | `382` archive/supplement annotations (`583` observations: `SB604.SG` `mt = J1c5c1` unflagged, `SB605.SG` `mt = H5c2` unflagged, `SB676.SG` `mt = H3w` unflagged; stray AADR manual Y library strings for `SB604.SG` and `SB676.SG` conservatively flagged) |
| Supplemental Y call | [supplemental_lineages.tsv](outputs/lineages/supplemental_lineages.tsv) | BAM-derived `method = markers` YFull call for `SB604.SG` (`J-ZS4306`, `YFull 12.03`, `support = supported`, `346` derived / `0` ancestral SNPs across 18 steps; all `3` covered daughter clades ancestral across `53` reads) |
| Cohort leads | [norwich_leads.tsv](outputs/norwich_leads.tsv) | Full six-genome `PRJEB55223` audit: `SB604.SG`/`SB605.SG`/`SB676.SG` admitted, `SB696.SG` retained as a documented research lead (`Questionable`), `SB606.SG`/`SB671.SG` excluded based on Study 05's archived-genome duplication finding |
| Reference trees | [trees.tsv](outputs/trees.tsv) | Extends `45_medieval_nw_europe/outputs/trees.tsv` (`4,983` rows) to `4,988` rows with verified PhyloTree RSRS 17.2 (`mt J1c5c`, `mt J1c5c1`) and YFull (`Y J-ZS4312`, `Y J-Y6384`, `Y J-ZS4306`) paths |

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

Pass `--annotation /path/to/v66.p1_1240K.aadr.PUB.anno` to additionally recheck the `SB604.SG`, `SB605.SG`, and `SB676.SG` rows directly against the public `AADR v66.p1` annotation file.
