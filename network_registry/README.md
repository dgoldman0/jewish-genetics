# Jewish historical network registry

The [source list](sources.tsv) identifies the public records supplied to the portable network collection. The family records and the Y and mitochondrial observations have separate evidence requirements. Both refer to the same historical roster.

* The [current Norwich-inclusive release](norwich_release/README.md) promotes the Norwich-inclusive `12 cM` panel (`381` profiles, `30` medieval roots, `164` measured links across `84` pairs) to the primary Jewish panel and the expanded `8 cM` panel (`318` measured links across `149` pairs) to its exploratory counterpart, alongside updated [family records](norwich_release/outputs/family/pedigrees.jsonl), [lineage observations](norwich_release/outputs/lineages/observations.tsv) (`581` calls), [Norwich cohort leads](norwich_release/outputs/norwich_leads.tsv) (`SB696.SG` retained as a research lead, `SB604.SG` outstanding for recovery, `SB606.SG`/`SB671.SG` excluded based on Study 05's archived-genome duplication finding), and the updated [PhyloTree RSRS 17.2 tree table](norwich_release/outputs/trees.tsv) (`H5c2 -> H5c`).
* The earlier 379-person [family roster](family/outputs/people.tsv), [relationships](family/outputs/relationships.tsv), [pedigree evidence](family/outputs/pedigrees.jsonl), and [lineage observations](lineages/outputs/observations.tsv) remain preserved untouched for historical baseline reproduction.

The source list gives repository paths and destinations in the portable collection. The paths recorded in historical input tables identify the originals at the cited revisions. The registry and the research studies can therefore evolve separately.

## What a family search adds

The [family evidence update](family/README.md) makes 72 pairs among the 28 medieval starting people available to a family search. The measured segments cover 69 of those pairs. The additional comparisons connect the daughter buried in Erfurt grave 51 to her mother and brother, and bring the earlier read evidence for ROQ7 at Tàrrega and I14736 at Erfurt into view. That cross-site comparison passed one of the two placement checks. All 110 main modern extensions remain unchanged.

Across the wider panel, the family search can use 118 pairs, including families in the comparison populations. The [review of 31 eastern nominations](family/outputs/reviews.tsv) keeps the two overlapping Qornet ed-Deir and Erfurt proposals open. They share one chromosome 3 test and supply no accepted route between the two sites. In the [comparison between the two groups](family/search/README.md), the same Erfurt woman ranked highest against both Qornet ed-Deir relatives across all markers. Neither score met the genome-wide threshold.

## Searching the historical lineage records

The [lineage registry](lineages/README.md) adds Y and mitochondrial searches to both historical panels. Of 379 people, 300 have at least one unflagged label. Only nine of the 46 documented pairs share an eligible exact label. The mother and children at Erfurt illustrate why the family records matter. All three carry U1b1, yet damage warnings on the mother and son keep these comparisons out of automatic matching. Their family ties remain available alongside the [lineage results for each reviewed pair](lineages/outputs/connections.tsv).

The [five-panel preview](lineages/HANDOFF.md) gives 606 people with a searchable label among the same 763 historical people. The five shared burials contribute seven repeated records. The search counts each record once and retains both sources.

The [current import list](sources.tsv) supplies the two Norwich-inclusive panels (`panel.jsonl`, `exploratory.jsonl`), seven family files, nine lineage tables, the Norwich cohort leads table, and the updated reference tree table (`20` rows total). The preserved 379-person baseline directories for the original family and lineage studies were numbered 13 and 23. The [path table](../study_paths.tsv) relates their registered names to the current directories.
