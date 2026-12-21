# Does a checked match improve the next search?

**Yes, when the aim is to explore the network around a person.** Starting with one medieval burial and six opportunities to check a pair, we reached an average of **3.36 people** by letting each supported match lead the next search. Repeating the search from the original person reached **2.60**. Following every candidate, including those whose checks failed, reached **2.64** through paths that survived review.

The reason for the gain matters for modern placement. A match lets us search the available DNA across another person's genome. A relative of that person can share DNA with them on a different chromosome from the one that led us there. In this replay, just **one of 47** paths through an intermediary had the same stretch in common all the way through. That case shows both the value of following a match and the amount of evidence we need before carrying an ancestral connection any further.

## An eighth choice becomes a second choice

A man recorded as ROQ4 was buried at Tàrrega in July 1348. Searching from his genome brought up a man buried at Erfurt, I13862, in second place. Their archived match survived two checks against directly observed DNA. On the next round, I13862 led to a woman buried at Erfurt, I14738. She ranked eighth from ROQ4, beyond the six checks available to the original search, and second from I13862.

![Two successive second choices reach the eighth-ranked direct comparison. Three archived segments overlap on chromosome 10.](figures/trio.svg)

We examined the remaining pair, ROQ4 and I14738, after fixing every search decision. All three pairs have a supported segment covering the same **16.4 centimorgans on chromosome 10**. The search itself proposed windows at 97–105 and 137–145 centimorgans. Neither overlapped the common stretch by the required four centimorgans. The [archived segments and observed mismatch counts](outputs/trios.tsv) revealed the overlap. An [earlier search involving ROQ4 and a later burial in Belgium](../../modern_placement/02_snowball/outputs/additions.tsv) concerns a different part of chromosome 10, between 18.44 and 25.88 million base pairs.

This was the only common interval of at least four centimorgans among [2,600 possible trios](outputs/census.tsv) in the eligible archive. Of those trios, 199 offered a path of two supported steps in the permitted time direction and 48 had support for all three pairs somewhere in the genome. Two of the 48 spanned the cemeteries. The expanding search visited 24 distinct trios in succession, including the one with a common interval. We counted these opportunities after seeing the case. A single success gives little information about how often this would work in another population.

**The question for the relationship study** is whether the three people could share one chromosome copy across that span. The common region runs from 79,258,451 to 92,472,343 base pairs on chromosome 10 of the GRCh37 reference, or 102.0298 to 118.4266 centimorgans on the archived map. Each check covers the corresponding pair's entire segment. The weakest of the six transversion checks was the final Erfurt comparison, with 95.7% of the background mismatch rate. For I14738 the direct data come from the shotgun record and the archived segment from the capture record. The [shotgun record](outputs/people.tsv) lacks damage and mitochondrial contamination estimates. The [capture records](../../modern_placement/01_medieval/outputs/recipients.tsv) flag damage for both Erfurt people. A comparison of the reads and the possible chromosome copies in all three people would help distinguish a single shared copy from coincident pairwise matches. The overlap alone leaves their degree of kinship open.

## What usually happened after a match

A woman buried at Tàrrega, ROQ5, led to I14740 at Erfurt on chromosome 1. From there the search reached I14847 on chromosome 11 and then I13862 on chromosome 22. It also reached I14738 on chromosome 9. All four connections survived the audit. Only the first was a supported direct match to ROQ5 under these rules. Each later comparison added information about people at Erfurt. Following the sequence back to Tàrrega would require evidence of what passed between them.

Across the [47 indirect arrivals](outputs/paths.tsv) at full coverage, the first and last people had an eligible archived segment in 33 cases. In 22 cases a segment between the endpoints passed both checks. These 22 arrivals represent 17 of the 37 distinct endpoint pairs. Only the chromosome 10 case had a common stretch across the path. The same trio appeared in reverse order from ROQ4 when we kept 10% of his search observations. It disappeared at 25%. These are repeated searches of the same people.

## How the replay worked

We used public records for six people from Tàrrega and 20 from Erfurt. All passed the earlier imputation quality requirement. These 26 people give 325 possible pairs. We hid its results from the ranking procedure, then let each model learn the result of one pair only when it spent a check on that pair. Two choices were made together at each of three rounds. Each move went to a person with the same or an earlier mean date. The burial date ranges overlap. These moves describe the order of a search and give no genealogical direction.

Twenty-five people had at least six possible targets. The earliest person could be found by others and had no eligible target of their own. The [registered comparison](DESIGN.md) counts each person once per starting search, provided every step back to the start passes the audit. A person reached from several starts contributes once to each. All models spent 150 checks per coverage level.

| Search rule | Full search data | 25% retained | 10% retained |
| --- | ---: | ---: | ---: |
| Keep the original person | 65 | 51 | 45 |
| Add each checked match as a search origin | **84** | **60** | **58** |
| Give extra weight to the shared stretch, original person only | 65 | 50 | 46 |
| Add checked matches and weight the shared stretch | 82 | 60 | 58 |
| Add every candidate, even after a failed check | 66 | 39 | 39 |

These [totals](outputs/totals.tsv) count arrivals across starts. We thinned only the original person's discovery observations. Each new origin retained its available coverage, and the checks used the full reserved data. This tests a sparse starting record when better evidence is available for follow-up. A newly sequenced low-coverage genome may also be hard to check.

Every full-coverage model produced the same 31 arrivals in the first round, counting each start separately. [Rounds two and three](outputs/cycles.tsv) added 25 and 28 with checked expansion, compared with 19 and 15 from the fixed search. Of the 25 starts, [14 gained, ten tied and one lost a person](outputs/changes.tsv). Removing each person in turn left a gain of 2 to 22 arrivals. Removing I13862 reduced the gain from 19 to two. The result depends considerably on which families entered the archive.

The [combined model met the registered criteria](outputs/tests.tsv) against the fixed search. It gained 17, nine and 13 arrivals at the three coverage levels. The smallest full-coverage gain after [omitting one person](outputs/omit.tsv) was one. Five of its 91 initially supported requests failed the audit, compared with eight of 73 from the fixed search. Giving extra weight to the shared stretch cost two arrivals compared with expansion alone at full coverage and added none in either sparse run. We therefore favor **expanding from checked partners using each partner's own scores** for a search around one person.

Skipping the check was costly for tracing a connection. At full coverage both checked and unchecked expansion found 87 pairs that passed both tests, counted across starts. With checked expansion, three lay beyond a link that failed the final audit. With unchecked expansion, 21 lay beyond failed links. With 10% of the starting observations those losses were eight and 34. The check helps preserve the connection to the starting person even when other routes yield many supported pairs elsewhere.

## What a shared budget changes

Several starts led back to the same people. The 84 arrivals in the expanding search used just **27 distinct supported pairs**, compared with 49 for the 65 fixed arrivals. To ask how many new pairs a whole study would find, we [repeated the comparison](FOLLOWUP.md) with one shared register. Each unordered pair cost one check and could be requested only once. Each round's results became available to every start. We varied the order in which starts proposed pairs 100 times.

| Starting set and budget | Fixed by start | Checked expansion | Expansion with interval weighting | Every candidate | All direct scores ranked together |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six people at Tàrrega, 36 checks | 5 | 12 | 12 | 18.96 | 6 |
| All 25 eligible starts, 150 checks | 51.39 | 51.08 | 52.27 | 54.22 | 57 |

Entries are [mean numbers of distinct pairs passing both checks](outputs/shared.tsv). The schedules measure the effect of search order on these same people. From Tàrrega, checked expansion reached eight people in Erfurt compared with three under fixed allocation. Both found four pairs across the two sites. **All seven extra pairs were within Erfurt.** Opening every candidate found more pairs, including some disconnected from the starting group. An average of 15.88 remained connected to a Tàrrega start.

With almost everyone already available as an origin, a simple ranking of all direct scores recovered 57 of the archive's 69 supported pairs. A new partner adds the most when that person opens access to a part of the network we could barely see. For a broad survey with many starting people, we would rank pairs together and keep the record of connections to each starting person separately.

## What the checks establish

We split 737,333 usable autosomal positions before ranking. About 60% determined the search, 20% informed the next round, and 20% remained sealed until we committed the choices. A pair needed an archived segment of at least 12 centimorgans. On that segment its mismatch rate had to be below 90% of its background rate and below background on transversions, a class of changes less susceptible to typical ancient DNA damage. The same segment had to pass again on the final positions. Among [325 pairs](outputs/pairs.tsv), 94 had an eligible segment, 78 passed the first check and 69 passed both. Adjacent positions are correlated and the archive was built from the same individuals. This retrospective test measures how well the search recovers specified evidence.

All [six previously studied pairs](outputs/benchmarks.tsv) appeared in the first round at full coverage and by the end at 25%. At 10%, fixed searches recovered five and checked expansion four, including the original Tàrrega–Erfurt pair ROQ7 and I14852. The [earlier read audit](../../medieval_jewish_kinship/outputs/stage3b_bam_damage_ibs0_audit.tsv) covers three benchmark pairs under the exact identifiers used here. Each showed less mismatch within the studied regions on both marker sets. These known relationships serve as a check on recovery. The broader set of 69 pairs has no corresponding claim of established kinship.

For [29 pairs](outputs/specificity.tsv) requested by checked expansion with eligible segments and at least three comparable substitutions, 24 passed both checks (82.8%). Replacing one person with someone from the same site and direct assay gave an average of 21.3% at the original coordinates. Each original pair received equal weight. The full set of 90 pairs with enough substitutions gave 73.3% and 11.3%, including three original pairs with insufficient observations as unrecovered. Selection of the original segments and the presence of relatives among substitutes limit this comparison to those positions.

## What the forecasts predicted across time

The [frozen forecasts](FORECAST.md) rank 26 medieval people against each of 17 older people. They differ only in whether a checked medieval match contributes on the same stretch. The update changed 213 of 442 ranks. Eight of the 51 places in the top three changed hands across seven older people. After the coverage check, 16 older people remained and seven of the 48 places had changed.

In the [completed evaluation](forecast_evaluation/README.md), each forecast placed one of 19 pairs with raw support at eight centimorgans in its top three. Both selected the same Trogir–Tàrrega pair and predicted a different chromosome from the observed segment. The primary density and location checks retained no segment that long. At six centimorgans, five eligible pairs passed those checks and raw verification. Neither shortlist included any of the five.

For modern placement, this supports using a checked historical match to look for more members of the community around that person. Carrying a particular match further requires checking the new person directly against the original one and tracing the relevant region. The present replay leaves the prediction of a modern person's ancestry untested.

[Reproduce the measurements and decisions](REPRODUCE.md) · [Return to the placement studies](../../modern_placement/README.md)
