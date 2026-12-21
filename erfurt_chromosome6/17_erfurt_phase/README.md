# Testing a chromosome 6 match between medieval Erfurt and four modern Ashkenazi participants

**Four modern Ashkenazi participants identified through the network appear to share a stretch of chromosome 6.** Across 795 additional markers, including 142 transversions, all four could carry the same allele at every position. Their statistically reconstructed chromosome copies agreed at every one of those markers in five of six comparisons. The connection to medieval Erfurt rests on fewer positions and a less certain reconstruction of the ancient chromosomes.

The boy buried in Erfurt grave 50 (I14853) and his mother in grave 19 (I14850) let us infer some of the DNA his father passed to him. The [original search](../../erfurt_family/16_erfurt_search/README.md) found a striking resemblance at 33–41 centimorgans (cM). Two other Erfurt burials, I14741 and I14851, share a measured stretch that includes this interval. Three modern participants had already appeared in two comparisons with I14741. A [review of the earlier public pair register](../../erfurt_family/16_erfurt_search/MODERN_PAIRS.md) brought in a fourth person, B0136, through a comparison that led to a different burial.

## What the network predicted

The earlier search recorded 41,315 starting comparisons across all panels. Of these, [57 Bray pairs](outputs/register.tsv) spanned the entire 8 cM. Six of 467 Bray participants permitted every observed paternal allele in the original interval. Five covered all 101 positions and one covered 100. Only three registered pairs had both members among the six. The [merged search](outputs/entries.tsv) had recorded these historical comparisons before the paternal reconstruction.

| Modern pair | Original window on chromosome 6 | Historical comparisons in the earlier screen |
|---|---:|---|
| B0014 and B0019 | 29–41 cM | Erfurt I14741 |
| B0019 and B0210 | 29–41 cM | Erfurt I14741 and the boy in grave 50 |
| B0019 and B0136 | 33–45 cM | A181025, Hajdúnánás in Hungary, 350–450 CE |

B0019 appears in every pair. The key question was whether the other three people also agreed with one another. We fixed those four people and the interval before examining additional positions from the original Bray array. These markers lay outside both aligned arrays used for discovery. They are new observations for the test, linked by inheritance to the original markers.

All six pairings among the four had **zero opposing homozygotes** at the extra positions. That includes B0014 with B0210, B0014 with B0136 and B0210 with B0136. An opposing homozygote means that one person carries two copies of one allele and the other carries two copies of the alternative. They cannot share an allele at that position under the observed calls.

Agreement between two people was common among [pairs already selected for sharing](outputs/groups.tsv). Of the other 54 registered pairs, 27 also had zero conflicts and 51 met the earlier tolerance for small numbers of conflicts. Among the 15 ways of choosing four of the six compatible people, **only the four identified through the network passed**. The other 14 groups had 10–22 conflicts apiece. The groups share people, and we selected this locus after looking at the network. These counts describe the discrimination achieved here. They supply no genome-wide significance estimate.

## Was the agreement on one chromosome in each person?

A person can carry a matching allele on one chromosome at one position and on the other chromosome at the next. We estimated the two copies separately with Beagle using only the modern participants. In each run we chose the copy that best fit the inferred paternal alleles on the original 101 positions and kept it fixed when evaluating all further positions.

| People included during phasing | Comparisons with all four chosen copies identical at 795 extra markers | Result of the remaining comparison |
|---|---:|---|
| All 467 Bray participants together | 3 of 3 | All agreed |
| Each candidate separately with the other five compatible people excluded | 2 of 3 | 91 differences, including 14 transversions, all in the first 4 cM |

The five agreeing runs recovered the same sequence. In the [exceptional run](outputs/quartet.tsv), only B0210's estimated copy changed. At positions with a reconstructed paternal allele, one switch between B0210's two statistically phased copies could explain the discrepancy. All six reconstructions agreed at the 342 additional positions in the second half, from 37 to 41 cM. These runs test sensitivity to phase estimation on the same genotypes. The one exception leaves the strict requirement for agreement across every run unmet.

## How far the evidence reaches into Erfurt

Only some markers can answer both the modern and historical questions. Of the 795 additional modern positions, **91** also have an inferred paternal allele. Those 91, the original 101 and another 32 on the previously aligned arrays give 224 jointly typed positions across the four modern people. At all 224, the chosen chromosome of each person matched the paternal allele in each full-panel run. This includes 39 transversions. The other two initially compatible participants, B0181 and B0374, had three differences in 224 and 27 in 223 respectively on their chosen copies. Each also had one contradiction on both copies.

| People compared with the inferred paternal transmission | Original positions | Additional positions | Total | Conflicts | Positions excluding the maternal alternative |
|---|---:|---:|---:|---:|---:|
| Two Erfurt burials | 716 | 290 | 1,006 | 0 | 87 |
| Four modern participants | 101 | 123 | 224 | 0 | 32 |
| All six people at the same positions | 56 | 66 | 122 | 0 | 17 |

These counts describe genotypes, allowing either copy at each marker. The rows overlap, and each uses positions called in everyone in that row. The [joint genotypes](outputs/intersection.tsv) permit the paternal allele at all 122 positions, including 22 transversions. At 17 positions, including three transversions, at least one person could carry only the paternal alternative. The joint comparison gained nine such distinctions beyond the original eight. Most sites have limited ability to distinguish the boy's parents.

The [archived Erfurt phase estimates](outputs/historical_phase.tsv) tell a more complicated story. For I14741 the chromosome chosen on the original markers differed from the paternal template at 126 of 1,334 positions. For I14851 the count was 74 of 1,073. Following every compatible allele would require at least eight changes of chromosome label in I14741 and seven in I14851. These counts describe the estimates and have no direct interpretation as historical recombinations. The earlier comparison of directly observed ancient alleles supported the boy's resemblance to I14851 in both marker sets and to I14741 in neither. The modern data make a common haplotype plausible. The ancient data still leave its continuous extent open.

### Checks prompted by the result

The [supplementary checks](PLAN.md) address two explanations for the agreement. The ancient genomes were imputed from a 1000 Genomes reference. Among its [5,008 phased copies](outputs/donors.tsv), the closest single chromosome differed from the paternal alleles at 31 of the 224 positions. Combining information from multiple donors could still influence the agreement.

We also used the four modern genotypes to predict an allele at sites where the family comparison could not assign a transmission. At 760 of the 795 extra sites, at least one modern participant carried two identical alleles, which fixes the only allele all four could share. Of these 760, 105 were in the imputation archive without an assigned transmission. At the [unassigned positions](outputs/unresolved.tsv) with confident historical genotypes, I14741 permitted the predicted allele at 60 of 60, including 11 transversions. Twenty-four of those 60 were heterozygotes and therefore permitted either allele. I14851 and the boy permitted it at 36 of 36 and 32 of 32 respectively, both below the 50-marker minimum. His mother had five conflicts in 44. Only I14741 had sufficient coverage for the registered minimum in this supplementary check. These comparisons reuse the ancient imputation.

## The Hungarian comparison

The fourth modern participant entered through an older historical comparison. The [direct observations from Hajdúnánás](outputs/hungary.tsv) give little support for extending the same paternal chromosome back to 350–450 CE. At 640 positions outside the discovery arrays with adequate comparison data, A181025 differed from the paternal transmission at 84, exactly the median in simulations based on 46 other 1240k records from Hungary. The maternal comparison had 76 differences. At 105 transversions the respective counts were 21 and 14. The remaining 41–45 cM of the earlier window provided almost equal counts outside the arrays, 36 and 37.

The [coverage simulation](outputs/recovery.tsv) recovered an inserted complete paternal copy in 4,692 of 5,000 trials (93.8%) on the pooled test and 3,119 (62.4%) when the paternal advantage had to appear in both halves. Backgrounds passed in 27 and zero trials respectively. These are conditional results under a model of single-allele sampling with 1% error on replaced alleles. It filled 24.5% of peer cells from marker frequencies. The observed comparison failed both tests. Shorter sharing could be harder to detect. The earlier pair association alone cannot establish a Hungarian origin, movement between communities or religious affiliation.

## The separate chromosome 3 lead

The [chosen copy for B0272](outputs/modern_phase.tsv) differed from the boy's inferred paternal alleles at **28 of 451 positions**, including six of 82 transversions. None of the [190 other participants](outputs/ranks.tsv) with complete calls at the same positions did as well. The median was 145 differences. Eight of the 28 differences conflict on both of B0272's chromosomes.

The two halves fixed before testing show where the resemblance lies. From 53 to 59 cM the chosen copy differed at two of 188 positions, including one transversion. From 59 to 65 cM it differed at 26 of 263. All three runs gave these counts. The first half is a candidate for shorter sharing. The original individual screen had only 23 peer-adjusted informative markers against its requirement of 30. The new comparison retains that qualification.

## Historical interpretation

A family relationship in a medieval cemetery gave us a prediction about people in a modern Ashkenazi sample. Of six people compatible with the sparse reconstruction, the earlier network singled out the four who also agreed across hundreds of additional positions. The first individual search had found only B0014 here. The value of the network in this case lies in its ability to identify a group whose additional DNA we could test.

The result supports investigating a haplotype that may already have circulated among people buried at Erfurt. A common ancestor could predate the boy's family by many generations. The evidence leaves its medieval frequency, the history of its transmission and the length retained from that period unresolved. The only evidence we have of the father's own DNA comes through his son. The study adds no person or measured relationship to the network.

[Registered questions](DESIGN.md) · [Methods and reproduction](REPRODUCE.md) · [Public inputs](outputs/inputs.tsv)
