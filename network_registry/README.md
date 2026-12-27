# Jewish historical network registry

The [source list](sources.tsv) identifies the public records supplied to the portable network collection. The family records and the Y and mitochondrial observations have separate evidence requirements. Both refer to the same historical roster.

* The [current three-Norwich-root + `ROQ12` release](norwich_release/README.md) promotes the three-Norwich-root `12 cM` panel with protocol-matched direct Norwich modern entries (`383` profiles, `32` medieval roots including `SB604.SG`, `SB605.SG`, `SB676.SG`, and un-imputed `ROQ12`, `197` measured links across `94` pairs, `1,918` modern entries) to the primary Jewish panel and the expanded `8 cM` panel (`367` measured links across `161` pairs) to its exploratory counterpart, alongside updated [family records](norwich_release/outputs/family/pedigrees.jsonl) (`88` birth records including `32` medieval starts, `58` arms including `ROQ12 × ROQ2`), [archive lineage observations](norwich_release/outputs/lineages/observations.tsv) (`584` calls with audited `AADR v66.p1` `Libraries`-token exemption on `SB604.SG`/`SB676.SG`), BAM-derived [Norwich YFull supplemental calls](norwich_release/outputs/lineages/supplemental_lineages.tsv) (`SB604.SG` `J-ZS4306*`, `SB676.SG` `E-FGC56002*`), [Norwich cohort leads](norwich_release/outputs/norwich_leads.tsv) (`SB604.SG`/`SB605.SG`/`SB676.SG` admitted, `SB696.SG` retained as a research lead, `SB606.SG`/`SB671.SG` excluded based on Study 05's archived-genome duplication finding), and the extended [PhyloTree RSRS 17.2 + YFull tree table](norwich_release/outputs/trees.tsv) (`5,142` rows including `Y E-PF2025..E-FGC56002`).
* The earlier 379-person [family roster](family/outputs/people.tsv), [relationships](family/outputs/relationships.tsv), [pedigree evidence](family/outputs/pedigrees.jsonl), and [lineage observations](lineages/outputs/observations.tsv) remain preserved untouched for historical baseline reproduction.

The source list gives repository paths and destinations in the portable collection. The paths recorded in historical input tables identify the originals at the cited revisions. The registry and the research studies can therefore evolve separately.

## How to use the validation filters

The [review of the current network](review/README.md) reproduces the reserved-marker screen for 94 pairs. Three more medieval pairs have support for investigation. ROQ7 and I14736 remain under review. The [previous tests](review/outputs/cross_panel.tsv), [rejected intervals](review/outputs/rejected.tsv) and [regional screens](review/outputs/regional.tsv) describe what the studies examined, including people outside the primary graph. The [Norwich entry tests](review/outputs/entries.tsv) apply to particular modern matches.

## What the earlier family search added

The [family evidence update](family/README.md) makes 72 pairs among the 28 medieval starting people available to a family search. The measured segments cover 69 of those pairs. The additional comparisons connect the daughter buried in Erfurt grave 51 to her mother and brother, and bring the earlier read evidence for ROQ7 at Tàrrega and I14736 at Erfurt into view. That cross-site comparison passed one of the two placement checks. All 110 main modern extensions remain unchanged.

Across the wider panel, the family search can use 118 pairs, including families in the comparison populations. The [review of 31 eastern nominations](family/outputs/reviews.tsv) keeps the two overlapping Qornet ed-Deir and Erfurt proposals open. They share one chromosome 3 test and supply no accepted route between the two sites. In the [comparison between the two groups](family/search/README.md), the same Erfurt woman ranked highest against both Qornet ed-Deir relatives across all markers. Neither score met the genome-wide threshold.

## Searching the historical lineage records

The [lineage registry](lineages/README.md) adds Y and mitochondrial searches to both historical panels. Of 379 people, 300 have at least one unflagged label. Only nine of the 46 documented pairs share an eligible exact label. The mother and children at Erfurt illustrate why the family records matter. All three carry U1b1, yet damage warnings on the mother and son keep these comparisons out of automatic matching. Their family ties remain available alongside the [lineage results for each reviewed pair](lineages/outputs/connections.tsv).

The [five-panel preview](lineages/HANDOFF.md) gives 606 people with a searchable label among the same 763 historical people. The five shared burials contribute seven repeated records. The search counts each record once and retains both sources.

The [current import list](sources.tsv) supplies 20 panel, family and lineage files and 25 review tables. The reference tree in the Norwich archive remains a study product. The portable collection maintains its own tree. The [path table](../study_paths.tsv) relates earlier study names to their current directories.
