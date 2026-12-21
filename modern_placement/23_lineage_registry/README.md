# Y and mitochondrial records for the Jewish historical panel

The [main lineage file](outputs/lineages.jsonl) and its [exploratory counterpart](outputs/exploratory_lineages.jsonl) cover all 379 historical profiles in the placement network. Of these, 347 have at least one reported label and **300 have a label eligible for automatic matching**. A search can start from a person with no measured autosomal segment. The 351 comparison profiles represent many communities. Membership describes their role in the study.

## Reading the family evidence alongside the labels

The boy in Erfurt grave 50, his mother in grave 19 and his sister in grave 51 all have the mitochondrial label U1b1. Archive damage warnings on the mother and son keep the three comparisons out of automatic grouping. The [family records](../13_family_evidence/outputs/pedigrees.jsonl) still identify both children of the same mother. The lineage search allows both full siblings and maternal half siblings. The separate [genome-wide comparison](../19_erfurt_pedigree/README.md) addresses whether the children also shared a father.

The woman in grave 45 illustrates the converse. Three other Erfurt burials have the same unflagged mitochondrial label, K1a1b1a. One of them, I14741, also shares a [measured stretch on chromosome 3](../13_family_evidence/outputs/measurements.tsv) with her. Those observations leave the route of inheritance open. Neither supplies a maternal explanation for the boy’s chromosome 5 match with her.

Across the panel, **9 of 46 documented pairs** share at least one exact label eligible for grouping. Whether a relative could transmit that lineage depends on the family path. Missing calls, warning flags and differences in the resolution of published labels also limit retrieval. These counts describe the register and give no estimate of sensitivity for kinship.

The [pair table](outputs/connections.tsv) reconciles 123 comparisons. The main family search can use 118, the exploratory search adds four and one remains under time review. The original [relationship ledger](../13_family_evidence/outputs/relationships.tsv) preserves sources, including 20 genome-wide leads of which 18 have additional support. The measured networks still contain 139 and 144 intervals respectively. A label contributes no interval or relationship degree.

The [Erfurt interval reviews](outputs/erfurt_reviews.tsv) preserve five selected comparisons at their original bounds. The [three-person check](outputs/erfurt_overlap.tsv) keeps the two chromosome 5 observations separate. At 26 of 1,026 positions the males had opposing inferred genotypes. The original reads support opposite alleles at all four of those positions covered in both. The [prior study](../22_erfurt_grave44/README.md) explains why following a single copy through the woman would be misleading.

## Sources and matching rules

| Historical group | People | Reported Y | Reported mitochondrial | Eligible Y | Eligible mitochondrial |
|---|---:|---:|---:|---:|---:|
| Erfurt | 22 | 8 | 19 | 5 | 11 |
| Tàrrega | 6 | 3 | 6 | 3 | 6 |
| Historical comparisons | 351 | 187 | 291 | 166 | 254 |
| Total | 379 | 198 | 316 | 174 | 271 |

The [source extract](outputs/annotations.tsv) uses the selected assay for 373 people in the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW). The Y field uses the archive’s automatic terminal notation with YFull 12.03. The extract retains the alternative notation, the manual entry and all archive warnings. The register requires a passing assessment, no archive warning and, for Y, no manual annotation. Of 28 people with unknown molecular sex, 16 have a Y entry. These entries remain in the extract for review. The searchable file contains Y records only for people recorded as male.

The [observations](outputs/observations.tsv) include 63 missing mitochondrial labels and one missing Y label. The archive marks five of those mitochondrial records as below its coverage threshold. The [Erfurt comparison](outputs/erfurt_labels.tsv) preserves the published labels alongside the exact archive assays, including three mitochondrial labels absent from the selected shotgun records. Earlier capture results for those burials remain outside automatic matching. In the [roster](../13_family_evidence/outputs/people.tsv), the field named `mt` describes quality. In the lineage extract it holds a haplogroup.

For the six Tàrrega burials, [Pallarés-Viña et al.](https://doi.org/10.3390/genes17030358) identify the samples in Table S1, mitochondrial labels in S6 and Y labels in S10. The register preserves the reported quality values and downstream exclusions. All six passed the existing study review. The three men lack X contamination estimates. The roster records that gap separately from the published lineage calls. The search compares reported text at the supplied resolution. It uses no branch tree.

[Registered design](DESIGN.md) · [Source digests](outputs/inputs.tsv) · [Search coverage](outputs/counts.tsv) · [Registry handoff and verification](HANDOFF.md)
