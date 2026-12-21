# Can the network recover a relationship the first search missed?

**Sometimes a later match gives us a reason to look again.** When the search began with the person buried at Tàrrega as ROQ4, it checked 142 of the 325 possible pairs. It finished with 43 supported pairs. We know from the complete medieval comparison that a further 26 pairs had support. Only **one of those 26** acquired a mutual contact in the network that grew from ROQ4.

Both members of that pair were buried at Erfurt. In round 21 the search connected each of them, I13864 and I14738, to a third person, I13867. One match lay on chromosome 7 and the other on chromosome 15. Checking the pair across the genome would have recovered a stretch of **18.58 centimorgans (cM) on chromosome 5**, already present in the [complete archive](../11_calibration/outputs/catalog.tsv) as segment 06/351. Both genome-wide kinship methods classified the pair as unrelated in every setting. The additional lead would have recovered evidence of sharing. Its family significance remains open.

The later quality filters retain the chromosome 5 match and exclude both intervals that pointed to it. Even with the original filters, recognizing the pair as a candidate would only be a first step. When we hid its link in the complete archive, the network [ranked the pair 71st](outputs/folds.tsv), outside all three review budgets.

This distinction matters for a search across communities. An isolated family connection may be the first evidence linking two groups. When we hid each of the ten supported Tàrrega–Erfurt pairs in turn, **seven had no mutual contact** even with every other original link available. A policy that waited for the network to suggest those pairs could wait indefinitely.

## What happened to known families?

The Erfurt father I14904 and daughter I13869 illustrate both the value of looking again and the importance of timing. They already resemble one another across so much of the genome that the [original local comparison](../11_calibration/README.md#why-the-parent-and-child-exposed-a-weakness) passed only one of 54 long intervals. That interval fell below the later density requirement. With the stricter filters, the two people still had four [mutual contacts](outputs/witnesses.tsv). Three of those people shared overlapping stretches with both, two on chromosome 3 and one on chromosome 9. This put the father and daughter **first for review**. The direct screen also ranked them first.

The archived search from ROQ4 checked them in round 7. Their first mutual contact emerged in round 13 and their first overlapping interval in round 19. This evidence could prompt a later review. It came too late to explain the original discovery. The other Erfurt parent–child pair, I14850 and I14853, had no mutual contact when their links were hidden. The direct screen ranked them first under both policies.

The cross-site case shows the cost of displacing a direct candidate. The person buried at Tàrrega as ROQ7 and the individual buried at Erfurt as I14852 had no mutual contact when their links were hidden. Under the stricter filters, alternating direct and network suggestions moved them from fourth to seventh, just outside a six-pair budget. The mixed list gained another cross-site pair, ROQ4 and I14738. **The cross-site count stayed the same and the family evidence changed.**

## Which comparisons would be worth running?

The [registered test](DESIGN.md) used the 26 people whose imputed genotypes reached a probability of at least 0.99 at 65% or more of sites. We counted a pair as supported if a segment at least 12 cM long passed the original comparisons on both reserved marker sets, including their transversion checks. We removed every link between the two people under consideration before ranking any pair. We retained the direct genetic scores computed at full available coverage. Each trial included the hidden pair and all pairs without support, giving 257 choices in the original network and 270 under the stricter filters. The latter require at least 220 markers per cM and exclude the centromere and two million bases on either side in addition to the original masks.

A mutual contact counts once. The interval ranking first counts contacts with a shared stretch of at least 4 cM and positive physical overlap. Ties go to the longest intersection and then the total number of contacts. Without an overlapping stretch, only the contact count separates pairs. Both network rankings abstain without a contact. The mixed list starts with the direct score and alternates with the interval ranking, skipping repeats. All lists reached each budget. Every number below counts hidden pairs recovered, with a separate budget for each trial.

| Network and checks per trial | Direct score | Contact count | Interval ranking | Mixed list | Expected at random |
|---|---:|---:|---:|---:|---:|
| Original, 6 | 13/69 | 12/69 | 15/69 | 19/69 | 1.61 |
| Original, 12 | 21/69 | 22/69 | 24/69 | 23/69 | 3.22 |
| Original, 24 | 29/69 | 34/69 | 35/69 | 36/69 | 6.44 |
| Stricter, 6 | 11/56 | 5/56 | 8/56 | 10/56 | 1.24 |
| Stricter, 12 | 15/56 | 7/56 | 9/56 | 16/56 | 2.49 |
| Stricter, 24 | 22/56 | 15/56 | 17/56 | 19/56 | 4.98 |

At six checks the mixed list [gained six pairs and lost none](outputs/changes.tsv) in the original network. Under the stricter filters it gained four and lost five. The [within-site and cross-site results](outputs/recovery.tsv) put the loss within sites, where eight of 50 hidden pairs returned to the list, compared with nine under direct screening. The mixed list failed the prior requirement of a gain under both policies. The direct ranking retains its place in the search.

The apparent precision of a rank can exceed the information in the network. In the original comparison the interval ranking placed 15 hidden pairs in the first six. Only nine were certain to fall there across the [ranges of tied scores](outputs/coverage.tsv). Twelve more had ties spanning sixth place. The registered order of identifiers resolved those ties. The trials also reuse people and markers. These counts describe retrieval in one archive.

### Recovering the same chromosome interval

Of the 69 original hidden pairs, 54 had a mutual contact. Six had shared intervals with a contact. Only three had an intersection that covered at least 4 cM of a hidden segment. **All three were the same three people** viewed from different sides of the [known chromosome 10 comparison](../06_replay/README.md). ROQ4, I13862 and I14738 shared a common span of 16.3968 cM. The same three comparisons survived the stricter filters. The [intersections](outputs/intersections.tsv) supply one example of localization. Whether all three carry the same inherited copy remains open.

## How much extra work would review create?

In the [24 completed rounds](outputs/rounds.tsv) from ROQ4 a contact appeared in advance for 18 of 43 successful comparisons, as well as 20 that yielded no accepted interval. Requiring an overlapping interval reduced the advance signals to two, both successful pair checks. Only one recovered the same location. A further 43 previously unsuccessful comparisons acquired contacts later, including seven that failed the marker checks and 36 with no eligible tract. None acquired an overlapping interval. Reopening every such comparison would generate 86 method requests at two methods per pair.

Applying the later filters to the complete archive removed support for 13 pairs. The network suggested nine of them, including two among the first six and four among the first 24. Only the father and daughter had overlapping intervals with a contact. The ordinary direct ranking also recovered two at six and four at 24. In the original complete network the 256 pairs without support included 143 with mutual contacts and zero with overlapping intervals.

We froze the [rankings](outputs/lock.tsv) before importing the archived decisions of READv2 and KIN, two genome-wide kinship methods. The benchmark families and the chromosome 10 example were already known. Each method had results for all 496 pairs of the 32 source records in four settings, combining all markers or transversions with the original or cross-site normalization. We checked the duplicate representation of I14852 and used one record per person in the eligible 26. The two methods used the archived source records. The direct screen used separate shotgun records for I14738, I14740 and I14847. Both identifiers remain in the [pair inventory](outputs/judgments.tsv).

Across those 325 comparisons, both methods consistently placed the two known Erfurt parent–child pairs in the first degree. For ROQ7 and I14852, READv2 gave third degree throughout. KIN gave third degree under its usual normalization and second under the cross-site normalization. For I13863 and I14851, both at Erfurt, READv2 gave third degree in three settings and unrelated in one. KIN gave unrelated in all four. That disagreement stays visible. The other 321 pairs received uniform unrelated calls. These settings reuse genetic observations. A negative close-kinship classification leaves more distant sharing open.

All 96 [method requests](outputs/requests.tsv) for the first 24 network suggestions under each policy could be answered from [saved results](outputs/history.tsv). The two lists can contain the same people. No fresh sequencing, imputation or kinship runs were needed. The exercise recovered **no additional close family**. It supports keeping shared contacts available for review, particularly after a change in the evidence rules. Direct checks remain essential for families with few sampled connections.

## Reproduction

The [input manifest](outputs/inputs.tsv) records the public sources, software revisions and file digests. The [earlier quality review](../11_calibration/outputs/people.tsv) supplies dates, assay, genome build, coverage, damage and contamination annotations, including unknowns. We matched those records to the original replay and reproduced both marker decisions on all 320 eligible long intervals. The unphased diploid totals for segments at least 12 cM long are descriptive. They do not affect selection or kinship summaries.

Run these commands from this directory. The first checks the committed public evidence. The second also reads the general tool's pinned Git objects and rebuilds every table in temporary storage.

```bash
python3 -B verify.py
python3 -B verify.py --tool ../../../genetic-network-discovery
```

[Rankings with each pair hidden](outputs/folds.tsv) · [All open pairs](outputs/rankings.tsv) · [Timing by pair](outputs/timing.tsv) · [Reviews at each budget](outputs/review.tsv)

A rank or round of zero means no selection or event in that column. Each review request binds the panel, both assay identities, method revision and required settings. A revised method can return a separate judgment for comparison. Review creates no accepted genetic interval, changes no active queue and leaves modern placement unchanged.
