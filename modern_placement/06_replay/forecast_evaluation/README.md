# Did a medieval relative improve prediction across time?

**The update gave us no advantage at the registered threshold of eight centimorgans.** For each of 16 older people, both forecasts chose three medieval people to investigate first. Each forecast found one pair meeting the original criterion in 48 choices (2.08%). Across all 416 eligible pairs, 19 met it (4.57%). Neither forecast located the right stretch of DNA for any of those 19 pairs.

The quality of the outcome data limits what we can learn from that result. The [primary study's separate audit](../../../medieval_jewish_kinship/outputs/stage4b_clean_density_audit.tsv) found **zero** cross-era segments of eight centimorgans or more with sufficient marker density outside the excluded regions. At that threshold we have no high-quality positive examples against which to measure the forecasts' ability to recover a relationship.

## What the one hit tells us

Both forecasts selected the same pair. The older person, I26707, was buried at Trogir in present-day Croatia between 1 and 200 CE. The primary study included this burial as a comparison control. The medieval person, ROQ13, was buried at Tàrrega in July 1348. Direct observations put ROQ13 third and suggested chromosome 9. Incorporating evidence from a checked medieval match moved ROQ13 to first place and suggested chromosome 2.

The [observed segment](outputs/segments.tsv) lay on **chromosome 1**. Across its 8.265 centimorgans the two people showed reduced mismatch in directly observed DNA, including at 78 transversions. The segment crossed the centromere region and had only 130 markers per centimorgan. The primary audit required at least 220 and excluded the centromere region. This example shows why a pair can count as a hit for the registered test and still give us little reason to follow the proposed interval.

## The shorter segments

| Minimum length and outcome | Direct top three | Updated top three | All eligible pairs |
| --- | ---: | ---: | ---: |
| 8 cM, registered raw verification | 1/48 | 1/48 | 19/416 |
| 6 cM, registered raw verification | 5/48 | 7/48 | 97/416 |
| 8 cM, also passing density and location checks | 0/48 | 0/48 | 0/416 |
| 6 cM, also passing density and location checks | 0/48 | 0/48 | 5/416 |

Each cell counts pairs with at least one qualifying segment. A centimorgan (cM) measures genetic distance. The [original scores](outputs/registered/rates.tsv) use the primary study's raw-verification flag. The last two rows are a [separate descriptive check](outputs/counts.tsv) made after scoring. Other comparisons among the same people share data, and the overall column includes the shortlists.

At six centimorgans, two pairs with raw support entered the top three when we used the updated ranks. The Alt-Inden burial IND009 paired with ROQ7 and the Venosa burial VEN013 with ROQ13. Neither produced a segment overlapping the proposed window by four centimorgans. Both fell below the density requirement. The [shortlists](outputs/shortlists.tsv) shared 41 of 48 places. Only seven choices changed across six older people. The difference between five and seven hits rests on those few substitutions.

Looking across all ranks, the update did predict two windows with at least four centimorgans of overlap at the shorter threshold. The Osijek burial I26753 and ROQ5 ranked 16th and shared 6.39 centimorgans of the proposed window. Their transversion check passed. The segment had only 71 markers per centimorgan and crossed the chromosome 1 centromere region. The Tharros burial I22119 and ROQ7 ranked 20th. Their overlap was 4.92 centimorgans, with 129 markers per centimorgan and a transversion mismatch ratio above one. The direct forecast had no qualifying overlap.

Among the five pairs that passed the raw, density and location checks at six centimorgans, the best direct rank was seventh and the best updated rank was eighth. All five showed reduced mismatch at transversions. Neither forecast picked their intervals. The primary audit's wider set contained 17 such raw-supported segments. The forecast's coverage rules excluded 12 of them, eight through a medieval record alone, three through an older record alone and one through both. The [coverage table](outputs/coverage.tsv) accounts for those exclusions.

## Implication for discovery

The [medieval replay](../README.md) showed how a checked match could help find another person in the same historical network. Here we tested a different decision, whether giving a checked relative extra weight on a shared interval makes that interval predictive across centuries. The result gives us no basis to increase that weight. The comparison leaves the value of a closer intermediate sample open. It tested neither modern participants nor the newer discovery tool's selection policy.

## Scope and reproduction

The two rankings were fixed before the primary outcomes arrived. The methods draw on overlapping genetic observations, so this is a prospective comparison across methods on known people. The scorer reconciled all 17 older quality records and 544 primary pair rows. The Carthage burial I35287 had 62.33% of sites at genotype probability 0.99 or higher, below the 65% requirement. The forecast used 26 distinct medieval targets, omitting five lower-confidence people and the duplicate library of I14852. The [pair table](outputs/registered/comparisons.tsv) flags the three medieval people whose direct and imputed calls came from different libraries. Each eligible older genome contributes equally to the [per-genome comparison](outputs/registered/by_genome.tsv).

Run `python3 -B verify.py` here. It checks the [input register](outputs/inputs.tsv), replays the unmodified scorer in a temporary directory, independently recalculates the 1,664 pair records across both forecasts and both thresholds, and reconciles the full density audit before checking the subset. The [plan](PLAN.md) distinguishes the pre-existing score from the later diagnostic. The forecast locks, the separate discovery register and its pending requests remain unchanged.
