# How many chromosome copies account for the repeated matches?

The [population study](../10_background_prediction/README.md) found 53 long matches between Italian Jewish and Ashkenazi participants across 41 regions on 18 autosomes outside chromosome 4. Two kinds of overlap contribute to those numbers. In some regions, several pairs appear to share the same stretch of DNA. In others, different chromosome copies match at the same positions.

**For 47 of the matches in 38 regions, the genotypes permit 43 or 44 local groups of matches.** This calculation assumes that each match represents one continuous inherited stretch. Six matches in three regions have no satisfactory joint interpretation. Even an exact count of local groups would leave the number of historical founders open. One person can transmit DNA at several locations, and two lineages at one location can descend from the same earlier copy.

The strongest new example is on chromosome 7. **Four participants match in all six pairings across 8.90 centimorgans.** Two belong to the Ashkenazi sample, one to the Italian Jewish sample and one to the French Jewish sample. Their genotypes allow a shared allele at every one of 428 fully typed markers. We cannot yet follow that allele along a single physical chromosome in each person.

## Where the count comes from

The [41 regions](outputs/regions.tsv) contain 32 single matches, six doublets and three triplets. Two triplets form chains. The first and last matches each overlap the middle one at different positions. We therefore tested every simultaneous intersection, including smaller sets within a triplet.

| Regions | Original matches | Compatible local groups | What determines the count |
|---|---:|---:|---|
| 31 single matches | 31 | 31 | Each pair passes the full-length genotype check. |
| Chromosomes 6, 7 and 13 | 6 | 3 | In each trio, one participant matches two others. Only the common-copy assignment fits. |
| Chromosome 1 and the later region on chromosome 3 | 4 | 4 | The two pairs in each region need different copies. |
| Chromosome 18 | 3 | 3 | Each intersection in the chain requires different copies. |
| Chromosome 9 | 3 | 2 or 3 | The second intersection spans just 0.36 centimorgans. |
| Earlier region on chromosome 3, chromosome 10 and chromosome 11 | 6 | Unresolved | No permitted assignment fits each complete region. |

The [region calculations](outputs/region_bounds.tsv) check each match along its length and each informative overlap. On chromosome 3 the common-copy model has four conflicts among 182 markers outside discovery, exceeding the 1% allowance. The alternative using different copies has 32 conflicts. On chromosome 10 even the best joint assignment has six conflicts among 108 markers. Two individual matches fail their full-length checks, one here and the singleton on chromosome 11. Accepting individual matches as given yields [44 or 45 groups across 39 regions](outputs/overlap_bounds.tsv).

### Three candidates for repeated inheritance

For each trio we compared three possibilities. A common copy could connect all three people. The person in both matches could instead have used a different copy in each. A third possibility is a triangle with a distinct copy for each of the three pairs. The marker counts below give conflicts outside the discovery set.

| Chromosome | Participants | Common span in centimorgans | One copy | Two copies | Triangle |
|---|---|---:|---:|---:|---:|
| 6 | Two Italian Jewish, one Ashkenazi | 7.73 | 0 of 516 | 61 of 516 | 217 of 516 |
| 7 | One Italian Jewish, two Ashkenazi | 8.90 | 0 of 243 | 26 of 243 | 103 of 243 |
| 13 | One Italian Jewish, two Ashkenazi | 4.57 | 0 of 259 | 18 of 259 | 103 of 259 |

These three [assignments](outputs/assignments.tsv) also have zero conflicts on discovery markers. All three persist after trimming 0.25 centimorgans from each end. A fourth comparison within the chromosome 10 triplet passes only at the original endpoints, and fails in the full triplet. Eight of the original 53 matches disappear with a different allele-frequency estimate. All six matches in the three trios have [overlapping counterparts](outputs/calls.tsv) under both estimates.

The three trios include [eight distinct people](outputs/participation.tsv). The same Italian Jewish participant matches two Ashkenazi participants on chromosome 7 and two others on chromosome 13. Across all 53 matches, one Italian Jewish participant accounts for 15 and two Ashkenazi participants account for eight each. Different genomic positions therefore still share participants.

![Conflicts under three assignments in each trio and numbers of full-span candidates in the second Ashkenazi sample](figures/comparison.png)

The [registered compatibility test](DESIGN.md) accepted every clean triangle control on these three intervals. At any marker with two possible alleles, two of the three pair-specific copies must carry the same allele. That allele occurs in all three people, even if the three copies are different. We therefore asked a narrower [exploratory question](CHECKS.md). How often does **only** the common-copy assignment fit? On each of the three grids this rule recovered 128 of 128 implanted common copies and accepted none of 128 examples of each alternative. After perturbing one genotype in a thousand on average it recovered 126–128 of 128 common copies and accepted at most two of 128 controls of any other type. These [controls](outputs/exclusive_controls.tsv) test the specified alternatives. They leave open changes of copy within a reported match.

Statistical phasing and local genealogies both had low sensitivity. Across 14 intersections, phasing recovered the same copy consistently in 10 of 448 known examples. The chosen chromosomes grouped together on local trees in 19 of 448 examples. Neither method reached the required 80% recovery. No observed group passed either test. The [low recovery](outputs/recovery.tsv) limits what that failure tells us about real inheritance.

### A fourth participant on chromosome 7

The three original participants have a [common neighbor](outputs/extensions.tsv) in the French Jewish comparison sample. All six pairwise matches cover positions 4,539,599–8,567,347 on chromosome 7 in genome build GRCh37. Assuming a shared copy, the genotypes determine its allele at 396 of 428 markers. Of the 243 markers outside discovery, 94 also lie outside the earlier check set.

Only one of the [47 feasible assignments](outputs/quartet.tsv) of the six matches to copies passes, the one assigning all six to a common copy. The 12 assignments lacking a copy shared by all four have at least 134 conflicts each among 243 markers. This inference assumes all six pair matches are continuous across the intersection.

The four participants also have [six qualifying matches elsewhere](outputs/outside.tsv). Their average genetic similarity outside chromosome 7 was ordinary for their sample groups. Of 5,000 [comparison quartets](outputs/background.tsv) with the same composition, 2,152 were at least as similar. The community labels describe the modern samples. They cannot locate the shared ancestors or establish a migration route.

## How widely do the segments recur?

We screened 467 additional Ashkenazi participants from the Bray study for alleles required by the original pairs. Across the 53 full spans, [108 people](outputs/recurrence.tsv) qualified on at least one, giving candidates for 36 matches in 30 regions. For 27 matches, two or more candidates qualified. **At 15 of those matches in 15 regions, the candidates also agreed with one another at additional markers absent from the original array**, within the error allowance. Those groups contain 57 distinct people. Three appear twice. The 15 original pairs involve six Italian Jewish and seven Ashkenazi participants.

The [whole-span tests](outputs/extra_markers.tsv) include nine candidates on chromosome 6 with no conflicts at 205 additional markers and ten on chromosome 8 with none at 220. The chromosome 6 match falls outside the trio interval. Five candidates for the chromosome 7 intersection had four conflicts among 115 additional markers. We therefore keep the chromosome 7 group at four people.

In the full-span controls the Bray search recovered 6,773 of 6,784 implanted carriers. The search of the remaining Behar participants recovered 6,783 of 6,784. Neither search accepted an unrelated control. The Behar search found six additional participants across six matches, including the French Jewish participant on chromosome 7. Four-centimorgan searches passed the control requirements for 25 of 53 matches in Bray and 48 of 53 in Behar. The full spans provide the more consistent comparison.

The extra markers test agreement within the second sample. The original participants lack measurements at these sites. Nearby markers helped select the candidates and the earlier [array comparison](../01_founder_ancestry/README.md) gave a frequency correlation of 0.8981 against a requirement above 0.90. These results provide exploratory evidence of recurrence. They give neither a population frequency nor a test of specificity to any community.

## What the medieval samples add

Four modern pairs had archived matches to the same person at Erfurt across at least four centimorgans. We compared each burial's directly observed alleles with the alleles required for modern sharing. The advantage below measures agreement in percentage points above other Erfurt participants typed at the same sites. Transversions provide a separate check less sensitive to common ancient DNA damage.

| Chromosome | Erfurt burial | Span in centimorgans | Agreement | Advantage | Transversion agreement | Transversion advantage |
|---|---|---:|---:|---:|---:|---:|
| 3 | I14737 | 10.39 | 73 of 90 | +7.4 | 7 of 9 | +2.0 |
| 5 | I13864 | 6.62 | 74 of 87 | +7.7 | 10 of 15 | −13.7 |
| 15 | I13865 | 8.35 | 97 of 109 | +14.5 | 17 of 20 | +14.2 |
| 22 | I14850 | 7.05 | 29 of 30 | +22.7 | 5 of 5 | +35.8 |

**Chromosome 15 has the clearest medieval support in this comparison.** The [direct observations](outputs/medieval.tsv) favor it on both marker sets. Restricting peers to the same capture assay and excluding flagged relatives leaves advantages of [13.8 and 11.8 percentage points](outputs/assay_checks.tsv). The chromosome 3 region has unresolved modern overlap. The chromosome 22 burial belongs to the eastern Erfurt group and carries a kinship flag. The chromosome 5 and 22 modern matches both disappear under the alternate frequency estimate. The [earlier chromosome 5 comparison](../02_medieval_networks/README.md) compared modern partners with their own groups, a different question. None of the new trios on chromosomes 6, 7 or 13 has an archived medieval overlap meeting the four-centimorgan minimum. No Tàrrega sample meets it in the 53 comparisons.

The [imputed Erfurt screen](outputs/ancient_search.tsv) had adequate coverage for 37 of 636 person–segment combinations and met the sensitivity requirement on none of the 53 spans. A [secondary comparison](outputs/conditioned.tsv) at lower coverage suggests a lead on chromosome 6. I13864 has three conflicts at 474 imputed positions and none at 92 transversions. Direct observations agree at 110 of 127 positions and 16 of 18 transversions. The corresponding advantages over other Erfurt core participants are 11.5 and 3.9 percentage points. The imputation and observations use overlapping evidence, and the archived corroboration is absent. A different burial, I13867, passed the screen for one of the original pairs. Across the trio intersection it shows six conflicts among 492 imputed calls, including two among 99 transversions. I13864 remains a candidate. On chromosome 7 the second imputed candidate, I14903, has a negative transversion advantage.

## How often would recurrence occur in simulated populations?

Recording the path of inheritance changed the length distribution. In 100 simulated panels with separation in 900–1200 CE, the full paths yielded 7,006 segments of at least eight centimorgans before detection. Simplifying those same trees yielded 1,006. The earlier pairwise model predicted about 6,760. The two representations agreed on common-ancestor times in 151,200 sampled checks across all six histories. We therefore used the retained paths. We also [repeated detection](DETECTION.md) using independent draws for each chromosome. The original and corrected runs agree on unthinned counts in every panel.

| Model | Panels reaching 53 detected matches per 100 | Panels with 40–66 matches per 100 |
|---|---:|---:|
| Separation in 200–500 CE, then isolation | 0 | 0 |
| Separation in 500–900 CE, then isolation | 1 | 3 |
| Separation in 900–1200 CE, then isolation | 29 | 8 |
| Early separation, contact in 900–1200 CE | 0 | 0 |
| Early separation, contact in 1450–1750 CE | 0 | 0 |
| Early separation, contact in both periods | 0 | 0 |

None of the [six histories](outputs/predictions.tsv) yielded the required 30 comparable panels in the primary experiment. We therefore used the history with the most comparable panels as an [exploratory benchmark](COUNTS.md). This selection prevents using the added simulations to rank histories.

Of 600 extra panels, 75 from 61 demographic backgrounds had 40–66 matches. Their median was 39 regions, ten matches above the region count, 18 chromosomes and seven maximal overlaps of at least two centimorgans. We observed 41 regions, 12 excess matches, 18 chromosomes and ten such overlaps. All four measurements lie within the central 95% of the [conditional simulations](outputs/benchmark.tsv).

Of 539 simulated overlaps, 71 traced to one ancestral chromosome at the midpoint by 40 generations, 224 by 60 and 243 by 80. At 60 generations the fraction was 42%, or 40% using only the first qualifying panel per background. Excluding the 43 overlaps where a participant contributed both copies gave 215 of 496, or 43%. With the earlier detection stream the same comparison before exclusions gave 234 of 512, or 46%.

The simulations illustrate why a count of regions can conceal both repeated inheritance and distinct copies. They do not assign those percentages to the observed matches. They also leave the [population timing decision](../10_background_prediction/README.md) open. Testing continuity on chromosome 7 would require enough independently phased markers in all four participants to detect changes of copy within the 8.90-centimorgan stretch.

See the [methods and reproduction instructions](METHODS.md), [decision table](outputs/decisions.tsv), [input manifest](outputs/inputs.tsv) and [vector figure](figures/comparison.pdf).
