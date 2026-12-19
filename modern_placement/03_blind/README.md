# What do we gain from a second medieval relative?

**Two relatives helped us predict which modern participants would fit the DNA pattern they shared. The gain was clearest for the pattern reconstructed from the medieval genomes. On directly observed ancient DNA, the advantage of using two relatives over one remained uncertain.**

The distinction matters for following a family across time. Suppose one medieval relative carries two different alleles at a position. Either could belong to the stretch inherited from a common ancestor. If the other relative carries two copies of the same allele there, we can infer which one the two shared. That gives us another clue to search for today. Even so, many modern people who fit the medieval clues individually disagreed with one another elsewhere on the stretch.

## Starting from the medieval evidence

In the [previous search](../02_snowball/README.md), earlier matches with modern people helped define where to look. Here we started from six medieval pairs, including the man recorded as ROQ7 from the July 1348 massacre at Tàrrega and the woman recorded as I14852 from an individual grave in Erfurt's communal Jewish cemetery, which closed in 1349. Their relationship spans the two communities. It leaves open where their common ancestors lived.

Of 219 archived segments from the six pairs, [54 lay outside the earlier placement and Italian Jewish–Ashkenazi starting intervals](outputs/segments.tsv). They cover 39 regions across all 22 autosomes. We froze the alleles we could infer from the medieval partners before scoring anyone in the wider modern sample.

We searched the 1,449 people in the public Behar array outside the 325-person pilot. Their population labels were withheld until the [scores were locked](outputs/locked.tsv). The [registered design](DESIGN.md) also included a separate comparison with 467 Ashkenazi participants in the Bray study. Their sampling background was already known. Both arrays have appeared in earlier work. These are new comparisons within existing datasets.

## Better predictions on the same stretch

On each full segment we ranked modern participants three times, using both relatives together and then each alone. We took the best-fitting 1% from each ranking and tested those people at reserved markers against the same allele pattern inferred from the pair. This comparison asks whether the second relative helps choose people who will fit that pattern. The [first placement study](../01_medieval/README.md) asked the harder question of predicting matches elsewhere in the genome.

In Behar, 49 segments in 34 regions on 21 chromosomes had enough information for all three rankings. A conflict means that the modern participant carries two copies of the opposite allele. The [score](outputs/gain.tsv) measures the reduction in conflicts relative to the number expected from background allele frequencies. It gives each chromosome equal weight.

| Sample and check markers | Using one relative, averaged | Using both | Gain in percentage points | Chromosomes favoring both |
|---|---:|---:|---:|---:|
| Behar, all | 13.47% | 16.18% | +2.71 | 17 of 21 |
| Behar, transversions | 13.32% | 16.63% | +3.31 | 16 of 21 |
| Bray, all | 26.49% | 28.93% | +2.44 | 13 of 20 |
| Bray, transversions | 25.73% | 28.52% | +2.79 | 15 of 20 |

The Behar gain passed the registered chromosome test (one-sided p = 0.0005). The advantage remained between 2.44 and 3.06 percentage points when [each pair was left out in turn](outputs/gain_omissions.tsv). Transversions, which are less vulnerable to ancient DNA damage, gave the same direction. The Bray estimate was less precise (p = 0.116). The two arrays differ in marker coverage and recruitment.

**What did the ancient reads themselves support?** We compared directly observed alleles from the medieval pair with those from other people at the two Jewish cemeteries and with those from six countries in Europe and the Mediterranean. At the reserved markers, Behar participants chosen by the pair showed 0.74 percentage points of extra agreement with the pair relative to the other cemetery burials, and 0.72 points relative to the regional comparisons. The [registered estimates](outputs/historical.tsv) were positive on both marker sets, with positive lower 95% chromosome bootstrap limits. The direction held for capture and shotgun comparisons separately.

That tells us something about the medieval people who defined the search. It still leaves the contribution of the second relative open. In a [further comparison within modern population groups](outputs/direct_gain.tsv), selecting people with both relatives improved the direct cemetery contrast by only 0.09 percentage points over selecting with one (95% interval −0.06 to +0.24). The regional gain was 0.08 points (−0.06 to +0.22). Both transversion intervals also included zero. Some of these reads contributed to the original imputation.

## How far the matches extended

Only **three people** in the wider Behar sample passed the full-segment check. The mean was 1.80 after reassigning reserved results among people in the same population groups (p = 0.261). This second primary test fell short of the registered threshold. The [source labels](outputs/matches.tsv) were `Mozabite`, `Orcadian` and `kumyks`. The first two matches had support in both genetic halves. In the third, one half contained only ten check markers, below the minimum of twelve. These observations give little basis for identifying historical connections to any of the three communities.

Bray yielded 45 full-segment matches involving 41 people in 12 regions, against a shuffled mean of 9.67 (p = 0.001). The earlier [Bray alignment study](../../jewish_founder_populations/01_founder_ancestry/README.md) missed its frequency calibration threshold. The present grid passed its own checks. We retain Bray as exploratory.

A long medieval segment might survive in shorter pieces. We searched 231 overlapping windows of eight centimorgans, a measure of genetic length. A person counted once in each region even when several windows matched. We then asked how much of the apparent signal could arise because nearby markers travel together.

![Observed counts compared with two shuffles for eight-centimorgan windows](figures/windows.svg)

In Behar, 124 people accounted for [131 matches in 20 regions](outputs/recurrence.tsv). Reassigning check markers across people gave an average of 45.9. That shuffle breaks local associations between search and check markers. A [stricter follow-up](FOLLOWUP.md) kept the two sets of markers together inside each half of a window and reassigned only the right halves. The expected count rose to **118.1** (p = 0.106). Restricting the comparison to groups of at least ten people gave 107 against 91.3 (p = 0.041). This exploratory result depends on the population grouping.

In Bray, 198 people accounted for 244 matches in 30 regions. The [intact-half comparison](outputs/halves.tsv) gave 182.1 on average (p = 0.001). The excess persisted after removing any one pair or chromosome. This supports continuity across some windows in that sample. It gives no estimate of how many carry a particular medieval copy.

## Four stretches worth following

One interval from two Erfurt relatives on chromosome 10 illustrates why the individual matches need a further check. One Behar participant and five Bray participants each fit the medieval pattern. We could compare all six at 58 additional positions where no overlapping medieval pair had supplied a required allele. At **20 positions**, one modern participant carried two copies of one allele and another carried two copies of the other. A single inherited copy shared intact by all six is difficult to reconcile with that pattern.

We applied the [same compatibility check](COMPATIBILITY.md) to every repeated interval, allowing disagreements at up to 1% of additional positions. In Behar, none of 21 assessable repeated short windows passed. In Bray, four of 41 did. All nine assessable repeated full segments in Bray exceeded the conflict allowance. Across both arrays, only the chromosome 10 segment had enough additional markers for this test. The second full segment and all 22 short windows lacked sufficient coverage.

| Medieval partners | Chromosome | Modern Bray participants | Conflicts at extra positions | Of which at transversions |
|---|---:|---:|---:|---:|
| Tàrrega ROQ7 and Erfurt I14852 | 3 | 2 | 1 of 110 | 0 of 26 |
| Tàrrega ROQ7 and Erfurt I14852 | 16 | 2 | 1 of 146 | 1 of 19 |
| Erfurt I14850 and I14853 | 8 | 2 | 1 of 141 | 0 of 36 |
| Erfurt I13869 and I14904 | 20 | 4 | 1 of 116 | 0 of 15 |

The first two windows return us to the original cross-site relationship. Two modern participants fit the chromosome 3 stretch at 67.30–72.39 million base pairs. Two others fit the chromosome 16 stretch at 28.27–52.03 million base pairs, well away from the [earlier lead](../02_snowball/outputs/additions.tsv) at 78.49–81.43 million base pairs involving a southern Italian comparison participant. The [additional markers](outputs/compatibility.tsv) test agreement among the modern people. The medieval alleles at those positions remain unresolved. Smaller groups also have fewer opportunities for disagreement. The four windows give us leads to investigate, with no estimate of the rate at which unrelated people would pass this check.

## What following a match into another community would mean

Consider the [24 participants in the Behar Basque sample](outputs/by_group.tsv). Five matched short windows. Two of them fit the same chromosome 15 window from the Tàrrega–Erfurt pair. Six other people from several comparison groups also fit it. Across all eight people, opposite homozygotes appeared at 36 of 74 additional positions. The group cannot readily be explained by one intact chromosome copy. That test leaves open whether any two of the eight inherited a shorter piece in common. The study kept the group together to avoid choosing subsets for agreement after seeing the results.

**For modern placement, the useful result is a way to prioritize intervals.** The wider comparison showed that short local patterns can recur even when evidence for agreement across an entire window is weak. Following every match into another community would carry those ambiguities forward. The four windows give us specific places to test whether the same alleles travel together on a single chromosome. The data leave individual descent, migration and conversion unresolved. We reserved the new genome from the Tàrrega burial recorded as ROQ12 and the revised read-level results for a prospective test.

[Reproduction, checks and data guide](REPRODUCE.md) · [Population-level results](outputs/by_group.tsv) · [Counts by region](outputs/by_region.tsv)
