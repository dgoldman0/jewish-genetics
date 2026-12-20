# A closer look at the chromosome 18 resemblance in Ottoman Marmara

**The woman from Zeytinliada and the infant from İznik resemble each other unusually closely across 3 centimorgans (cM) of chromosome 18.** We see the resemblance even on DNA fragments that miss every marker in the original analysis. The new evidence also locates several disagreements in the wider 10.5 cM match and one inside the most promising 3 cM.

The woman from burial ZK-77 at Zeytinliada, recorded as I14820, died at about 30–35 years of age. The male infant from burial M3b at İznik-Yenişehirkapı is recorded as I14844. Their [direct radiocarbon dates](outputs/people.tsv) span 1479–1635 and 1490–1639 calibrated CE, respectively. The two burial places lie about [163 km apart](../09_marmara_chr18/README.md). Their lives could have overlapped, or generations could have separated them. The [original publication's sample table](https://doi.org/10.1126/science.abm4247), rows 776–777, records no detected relatives for either person.

The additional DNA strengthens the case that these two people inherited a short stretch from a common ancestor. How widely this combination of alleles circulated in Marmara remains an open question. The observations give us no defensible degree of kinship and no basis for adding either person to the Jewish kinship network.

## Where the resemblance is strongest

The [earlier marker analysis](../09_marmara_chr18/README.md) found unusual agreement in the first 5.25 cM of the proposed match. The strongest 3 cM within that first half contained no conflicting genotypes among 128 jointly called markers. For the new test we kept the boundaries fixed and excluded all 37,150 panel positions on chromosome 18. That left [3,307,717 positions](outputs/map_audit.tsv) in the mapped region where each person had at least one usable read.

Ancient DNA reads from the same person can differ through ordinary genetic variation, damage or sequencing error. We measured how often a read from the woman differed from a read from the infant, then subtracted the average rate at which two reads from the same person differed. This left an **excess difference** between people. We compared that excess with the rest of chromosome 18 after allowing for both people's read depths and the distance to the nearest panel marker. For this comparison we used positions with at least two reads from each person.

| Interval on chromosome 18 | Positions compared | Excess differences per million positions | Matched expectation per million | Reduction |
|---|---:|---:|---:|---:|
| 49–51.25 cM, around the original disagreement | 27,464 | 929 | 1,069 | 13% |
| **51.25–54.25 cM, strongest 3 cM** | **51,629** | **338** | **1,033** | **67%** |
| 49–54.25 cM, both portions together | 79,093 | 543 | 1,046 | 48% |
| 54.25–59.5 cM, second half | 109,774 | 767 | 1,069 | 28% |
| 49–59.5 cM, original full span | 188,867 | 673 | 1,059 | 36% |

The [3 cM comparison](outputs/excess.tsv) gives the clearest result. Across the two people we estimated 2,724 differences per million positions against 3,871 expected. Accounting for variation within each person gave the 67% reduction in excess differences shown in the table. We cannot translate that percentage into a probability of kinship.

Both the 3 cM interval and the first 5.25 cM met the [registered test](DESIGN.md). Agreement persisted under stricter read filtering, on transversions alone and after dropping each successive 0.75 cM portion in turn. Transversions are less sensitive to the most common ancient DNA damage. Even when we restricted the analysis to fragments that touched no panel position, the [26,570 remaining positions](outputs/outcomes.tsv) in the 3 cM interval showed a 67% reduction in excess differences. This comparison uses different fragments from the original panel observations, drawn from the same two libraries.

## What interrupts the apparent match?

At chromosome 18 position **28,748,936** on the GRCh37 reference, all 16 observations in the woman carried C and all 17 in the infant carried T before filtering. The original filter retained 16 and 14. The [stricter count](outputs/molecules.tsv) removed ten bases from each end, raised the quality requirements and excluded clipped or gapped alignments.

| Person | Strict observations | Distinct endpoint pairs | Forward and reverse | Read groups | Closest distance to either end |
|---|---:|---:|---:|---:|---:|
| Woman | 13 C | 13 | 9 and 4 | 5 | 12 bases |
| Infant | 8 T | 8 | 5 and 3 | 6 | 10 bases |

All retained bases had mapping quality 37 and base quality 36. The difference persists well inside distinct fragments in both directions. Repeated counts of the same fragment or damage confined to the ends of reads offer poor explanations. Each person contributed a single library, so the read groups cannot check for errors shared across that library.

The surrounding DNA makes the disagreement harder to dismiss. In the 2.25 cM around this position, [four additional positions](outputs/conflicts.tsv) carried opposing unanimous bases with at least six reads per person under both filters. One lies just 7,028 bases away at position 28,741,908. The woman's 11 strict reads carried A and the infant's 10 carried T, a transversion. This position is one base from a panel marker. The other three disagreements also appeared on fragments that missed the panel entirely.

Inside the strongest 3 cM, we found [one position with opposing unanimous bases](outputs/opposing.tsv) among 10,326 positions with at least six reads in each person. At position **30,356,647**, the woman had eight T observations and the infant had twelve C observations. Six T and eight C survived the stricter filter. The position lies 1,797 bases from the nearest panel marker. None of the 3,655 positions with at least ten reads per person showed opposing unanimous bases. The woman had too few reads at the disputed position to include it in that test. Reading only one of a person's two copies by chance can produce a unanimous call at modest depth.

Across the second half of the original match, all nine earlier conflicts retained support from distinct fragments in both orientations. We found ten further disagreements between markers, seven of which persisted under the stricter filter. This concentration of opposing bases weighs against treating the entire 10.5 cM as one inherited copy.

## How exceptional is the shorter stretch?

None of the [26 nonoverlapping comparison windows](outputs/controls.tsv) of length 3 cM elsewhere on chromosome 18 showed as much agreement after matching. The same held for all 16 comparison windows of length 5.25 cM. The small number of windows made their starting positions worth checking.

In a [supplementary analysis](CONTROL_GRID.md) we moved the comparison windows in quarter-cM steps. We also examined the two flanks adjoining the original 10.5 cM span, which the first comparison had set aside. The counts below show how often a window reached the observed agreement **both overall and on transversions**.

| Fixed interval and filter | Starts elsewhere on chromosome 18 | Starts in the lower flank | Starts in the upper flank |
|---|---:|---:|---:|
| 3 cM, original filter | 0 of 320 | 0 of 31 | 0 of 31 |
| 3 cM, stricter filter | 0 of 320 | 0 of 31 | 0 of 31 |
| 5.25 cM, original filter | 0 of 302 | 0 of 22 | 0 of 22 |
| 5.25 cM, stricter filter | 0 of 302 | 3 of 22 | 0 of 22 |

The [three overlapping windows](outputs/moving.tsv) in the lower flank start at 38.75, 39 and 39.25 cM. They show that comparable agreement can occur nearby under the stricter filter. The [transversion comparison alone](outputs/origins.tsv) also gave less separation. For the 3 cM interval, one of 320 exterior starts matched the primary result on transversions and 17 matched the stricter result. These windows overlap, and we chose the pair and the intervals in earlier searches. The counts describe this chromosome in these two people.

## What this changes for the historical question

The woman and infant first drew attention because they ranked highest in a [separate comparison with medieval Erfurt on chromosome 19](../08_iznik_infant/README.md). The new evidence concerns their resemblance to each other on chromosome 18. If they inherited these 3 cM from the same person, that ancestor could have lived long before either burial. The overlapping burial dates alone give us little reason to place that ancestor in Ottoman times.

The single disagreement inside those 3 cM leaves continuity uncertain even there. Comparing different parts of the same two genomes tells us where they resemble each other most. Establishing how specific that resemblance was to their families requires comparable observations at the same location in other people. The earlier search among [39 other Anatolian people](../09_marmara_chr18/README.md) found no dependable third carrier, and 21 had too few observations for the primary 3 cM test. We retain the pair as a lead for shared ancestry within Marmara. The sixth- and seventh-degree estimates depended on the longer match. Neither estimate carries forward, and the connection to Erfurt remains unresolved.

The [reproduction guide](REPRODUCTION.md) gives the sources, read checks, calculations, timings and comparison of repeated runs.
