# Does the woman in Erfurt grave 45 fit the children's paternal family?

The [daughter's comparison](../20_erfurt_daughter/README.md) led to I13867 on chromosomes 1 and 4. Her brother already had a [chromosome 5 comparison](../16_erfurt_search/README.md) with this woman. Condition on I14850 as mother of I14853 and I14898. Use the four public single-allele records together. Represent each father as an unsampled person. Count every sampled allele once in a fit. Neither the reconstructed paternal alleles nor the imputed genotypes enter the likelihood.

## Data and chronology

Pin the public studies at aedddbc and Genetic Kinship at cbf3c53. Check identities, dates, age at death, assay, damage, contamination fields and GRCh37 coordinates for the four 1240k records. Use the Study 19 autosomal input checks, exclusions on chromosomes 6 and 8, and minimum counts of two observed people, 14 outside observations and two copies of each allele outside the family. Start with that study's 28 references. Remove I13867 and the lower-coverage member I14854 of the recorded second-degree pair I14854 and I14855. Repeat with just 1240k references. Space the all-marker and transversion maps independently at 0.05 cM from eligible unspaced calls.

Use broad birth constraints from the burial intervals through 1349 and recorded ages. For 50+ permit ages 50–100 as a sensitivity to the open upper bound. Require some possible calendar with each parent 12–60 years older than each child, following the network feasibility rule. These are feasibility bounds without probabilities. Age at death alone does not order births. Keep the different historical genetic groupings visible. They supply no parental assignment.

## Competing histories

Use the experimental explicit-pedigree comparison with the two recorded maternal links fixed. Compare a full-sibling family without a recent link to the woman against each of the following relationships on the paternal and maternal sides separately. The degrees refer to the children.

| Relationship of the woman | Degree |
|---|---:|
| Mother of a parent | 2 |
| Full sister of a parent | 2 |
| Grandmother of a parent | 3 |
| Full sister of a grandparent | 3 |
| Half sister of a grandparent | 4 |
| Half first cousin of a parent | 5 |
| Half first cousin of a grandparent | 6 |

Include one two-sided history in which she is a great-grandmother on each side through distinct children with unrelated other parents. Include two controls with the woman outside the family in which the children's fathers are unrelated to each other or full brothers. These alternatives test whether the assumed sibling relationship drives the apparent link. The finite set samples possible relationships. It cannot cover all background sharing or every pedigree loop.

## Order of testing and interpretation

1. Fit the 19 autosomes other than 1, 4 and 5 first. Record scores by chromosome and freeze the leading histories, including the best paternal and maternal histories, before scoring the three reserved chromosomes. Group into no recent link, paternal, maternal and both. Compare best scores within groups, retaining every history within two natural log units of the best. Preserve ties within 0.00001. Report the difference from the same full-sibling family without a recent link to the woman. Do not sum across marker sets. Repeat the comparisons omitting each fitted chromosome in turn and with the same-assay reference restriction.
2. Test those frozen choices on chromosomes 1, 4 and 5 separately and together. Also restart at the exact bounds of the two overlapping chromosome 1 windows, the chromosome 4 window and the earlier chromosome 5 comparison. Report how many positions compare the woman with each family member. Never add overlapping scores. The windows were chosen from previous whole-genome work. This separation tests consistency across chromosomes and cannot provide independent replication.
3. Substitute each outside Erfurt reference with at least 400,000 sites on the same 1240k assay for I13867. Exclude both people from the frequency counts and require the same observed positions for each member of a comparison. Score the 19 chromosomes for both people on that matched map. Separate Erfurt-ME and Erfurt-EU comparisons. These controls test whether background in the actual community produces similar evidence. They have no certified absence of distant kinship and supply no null distribution for the previous search.
4. Simulate 32 families per eligible history on the two primary maps of the 19 chromosomes. Use a single gene drop per family on the union of positions, retaining the family's missing observations, reference counts, chromosome resets, Poisson recombination and 0.5% allele error. Score both marker sets separately. Record rank, retained histories, group and degree recovery and misclassification. Use a short pilot before scaling, fixed seeds and at most four low-priority workers on GEEKOM. Compare a second pass over the observed fits and replay at least one simulation per history.

A side counts as resolved only if both primary marker sets retain that side alone, each chromosome omission keeps its lead, and the restricted reference comparison gives no exclusive opposing side. Require at least 24 of 32 unique joint side recoveries for each retained history and at most four false side assignments in 96 no-link controls. Require positive combined reserved-chromosome evidence versus the no-link family on both maps and stronger support for that side than each matched Erfurt-ME comparison on both maps. A degree additionally requires a single common degree, with the same recovery requirement for side and degree together. Show unresolved results and measure sensitivity even if no assignment passes. Simulations measure the specified inheritance model. A weak fit at low power leaves more distant sharing open. Keep all earlier observations, network links and historical labels unchanged.
