# Norwich-inclusive Jewish network release (`norwich_release`)

This release promotes the Norwich-inclusive `12 cM` panel from [Study 14](../../historical_network/14_norwich_network/README.md) to the primary Jewish panel (`381` historical profiles, `30` medieval roots, `164` measured links across `84` pairs) and the expanded Norwich-inclusive `8 cM` panel to its exploratory counterpart (`318` measured links across `149` pairs), alongside updated family evidence, Y and mitochondrial lineage files, cohort leads, and PhyloTree reference paths. The earlier 379-person registry exports in [../family/](../family/README.md) and [../lineages/](../lineages/README.md) remain preserved untouched for historical baseline reproduction.

## Release inventory

| Artifact group | Key files | Summary |
|---|---|---|
| Promoted panels | [panel.jsonl](outputs/panels/panel.jsonl), [exploratory.jsonl](outputs/panels/exploratory.jsonl) | `381` people (`+SB605.SG`, `+SB676.SG`), `30` roots, `1,916` participants, `1,566` entries, `912` proposals; `164` main links (`84` pairs) and `318` exploratory links (`149` pairs) |
| Family evidence | [people.tsv](outputs/family/people.tsv), [relationships.tsv](outputs/family/relationships.tsv), [pedigrees.jsonl](outputs/family/pedigrees.jsonl), [exploratory.jsonl](outputs/family/exploratory.jsonl) | `381` roster rows, `30` medieval birth ranges (`+SB605.SG`, `+SB676.SG` `1050–1250 CE`), `57` preserved family arms, updated main/exploratory segment counts across every linked or reviewed pair, `31` eastern reviews, and chr3 QED-7 test |
| Lineage evidence | [annotations.tsv](outputs/lineages/annotations.tsv), [observations.tsv](outputs/lineages/observations.tsv), [counts.tsv](outputs/lineages/counts.tsv), [connections.tsv](outputs/lineages/connections.tsv), [bindings.tsv](outputs/lineages/bindings.tsv) | `381` archive/supplement annotations (`581` observations: `SB605.SG` `mt = H5c2`, `SB676.SG` `mt = H3w` unflagged, `SB676.SG` `Y` uncertain with stray manual library flag `SB676_S1_L004`) |
| Cohort leads | [norwich_leads.tsv](outputs/norwich_leads.tsv) | Full six-genome `PRJEB55223` audit: `SB605.SG`/`SB676.SG` admitted, `SB696.SG` retained as a documented research lead (`Questionable`), `SB604.SG` outstanding for recovery, `SB606.SG`/`SB671.SG` excluded based on Study 05's archived-genome duplication finding |
| Reference trees | [trees.tsv](outputs/trees.tsv) | Extends the `37_carpathian_migration` tree table with exact PhyloTree RSRS 17.2 path `mt H5c2 -> H5c` (depth `15`) so both `SB605.SG` (`H5c2`) and `SB676.SG` (`H3w`) project into `context/merged/projection.jsonl` |

## Reproduction and verification

Run from `network_registry/norwich_release/`:

```sh
python3 -B build.py --mt-xml ../../../adna-cross-site-kinship/21_lineage_branches/work/refs/mt.xml
python3 -B verify.py --tool ../../../genetic-network-discovery --mt-xml ../../../adna-cross-site-kinship/21_lineage_branches/work/refs/mt.xml
```

Pass `--annotation /path/to/v66.p1_1240K.aadr.PUB.anno` to additionally recheck the `SB605.SG` and `SB676.SG` rows directly against the public `AADR v66.p1` annotation file.
