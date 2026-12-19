# How old are the two chromosome matches with Erfurt?

**Neither match can yet be assigned to a historical period.** If each trio inherited one continuous copy, its common ancestor must have lived by the time of the medieval person in that trio. The [Erfurt study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9793425/) places the burials broadly around the fourteenth century. The genetic tests leave open how much earlier each copy was shared.

| Chromosome | Italian Jewish participant | Ashkenazi participant | Person buried at Erfurt | Common interval |
|---|---|---|---|---:|
| 5 | ItalyJew3 | ashkenazy7e | I13864 | 6.62 centimorgans |
| 15 | ItalyJew10 | ashkenazy9w | I13865 | 8.35 centimorgans |

The [earlier reconstruction](../06_shared_copies/README.md) found a possible common allele at every marker passing the quality threshold. It remains uncertain whether those alleles belong to the same inherited copy throughout. We tested how well the available measurements could date such a copy even if inheritance were certain.

## What the ages tell us

We simulated ancestors living in 300, 700, 1050 and 1225 CE. With the dates equally represented, chance gives 25% correct. The [registered test](DESIGN.md) required 80% overall and at least 70% at each date. **Segment lengths recovered the right date in 36% of tests.** Even grouping the two earlier dates against the two later ones gave [66% correct](outputs/length_binary.tsv), with 50% expected by chance.

![Recovery of the four dates and the additional Erfurt comparison](figures/comparison.png)

Relate estimates local family trees. CoalNN estimates the ages of pairs of chromosome copies. We tested each method with 64 known examples per chromosome, first with the correct copies and again with errors typical of statistical reconstruction. The chart shows the second test after allowing for systematic bias. [Accuracy ranged from 19% to 36%](outputs/accuracy.tsv). With the correct copies, Relate placed 118 of 128 examples earlier than 300 CE. CoalNN placed all 128 more recently than the medieval person. These are limitations of the short spans, marker grids, controls and model settings tested here.

GEVA estimates when a mutation arose. An old mutation can pass through a much more recent common ancestor. We selected one of four eligible markers on each proposed sequence and used a separate panel of modern chromosomes. The [joint estimates](outputs/ages.tsv) varied severalfold with filtering. On a [simulated mutation](outputs/variants.tsv) that arose 2,276 generations ago, the filtered estimate was 4,282 generations. Neither marker supplies a date for the match.

## Why chromosome 15 merits a closer look

All three [pairwise lengths](outputs/lengths.tsv) on chromosome 15 lie between 8.45 and 9.39 centimorgans, close to the 8-centimorgan search threshold. In all nine simulation settings, the [lengths among qualifying matches](outputs/fit.tsv) resembled the 300 and 700 CE examples more closely than the 1050 and 1225 CE examples. Older segments that survive the search tend to lie close to its minimum length.

The chance of surviving the search changes sharply with age. For every 100,000 simulated tracts in the primary model, about [4 qualified at 300 CE and 1,713 at 1225 CE](outputs/selection.tsv). We lack an estimate of how many ancestral tracts were available at each date. The two comparisons therefore give a reason to study the distribution of lengths in a larger sample. They give no reliable preference for a Roman or medieval ancestor in this trio.

## Which chromosome did the second person in Erfurt share?

I14738 and I13864 have an [18.58-centimorgan match](outputs/overlap.tsv) spanning the chromosome 5 interval. The evidence favors **the other copy of I13864’s chromosome 5**. At sites distinguishing the two copies, 31 of 34 informative imputed genotypes favored that copy at a genotype probability of at least 0.90 and 26 of 28 at 0.99. Capture and shotgun observations from I14738 favored it at 22 of 35 and 27 of 44 sites. Both assays also favored it at transversions, with 5 of 8 and 8 of 12 sites. These are two measurements of one person. The [direct signal was concentrated in the second half](outputs/comparison.tsv). I14738 adds information about how the copies differ and supplies no independent date for the proposed Italian–Ashkenazi match.

The boundaries introduce a second difficulty. In the simulated tree a crossover ending a three-way stretch interrupts at least two of the three pairwise matches. At least one pair must then span exactly the common interval. On chromosome 5 even the shortest pair extends 1.65 centimorgans beyond that length. Such a discrepancy occurred in about 2–3% of selected simulations with an endpoint error standard deviation of 0.5 centimorgans and 16–17% with a standard deviation of 1 centimorgan. The actual endpoint error is unknown.

An [exploratory check of nearby genotypes](ENDPOINTS.md) found incompatible markers [8.06 centimorgans apart](outputs/flanks.tsv), leaving just enough room for a shared stretch of 8 centimorgans under exact calls. The measurements allow that extension. Establishing it requires following the same copy across the interval.

The [methods and reproduction instructions](METHODS.md) describe the assumptions, [known-age controls](outputs/genealogies.tsv), [additional tests](RESOLUTION.md) and [decision for each chromosome](outputs/decisions.tsv). The time of a common ancestor at one position would still leave the date and direction of movement between communities open.
