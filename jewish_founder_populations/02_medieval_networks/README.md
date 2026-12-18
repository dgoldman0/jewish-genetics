# Modern matches that also connect to medieval Erfurt

Three of the 77 long matches between Ashkenazi participants and Italian, Turkish or Moroccan Jews also connect **both partners to the same person buried at Erfurt**. All three involve Italian Jews. They link three distinct pairs to three different burials on three chromosomes. These are candidates for ancestry shared across the communities.

![Observed and expected counts of three-way matches at Erfurt and Tàrrega](figures/comparison.png)

## From two matches to three

The [previous comparison](../../medieval_jewish_diaspora/06_italian_ashkenazi/OVERLAP.md) asked whether either partner had an overlapping medieval match. Here we required all three pairwise matches to extend for at least 8 centimorgans (cM) each and to overlap across at least 4 cM. In 9,999 shuffles preserving each person's medieval matches together within the same modern group, the mean was **0.044 segments**. No shuffle yielded three or more (one-sided p = 0.0001 including the observed assignment). The null describes exchangeable profiles within these samples. Shared genotyping features and the correlations between pairwise matches can also influence this comparison.

| Erfurt burial | Chromosome | Common length in cM | Additional markers | Transversions |
|---|---:|---:|---:|---:|
| I14737 | 3 | 10.39 | 120 | 13 |
| I13864 | 5 | 6.62 | 112 | 19 |
| I13865 | 15 | 8.35 | 143 | 22 |

The [three intervals](outputs/observed.tsv) persisted at 6 cM and with alternative modern allele frequencies. Each burial omission left the count above its shuffle mean. On 375 additional observed markers, the medieval allele agreed with an allele drawn from the two partners **6.29 percentage points** more often than with one drawn from their respective comparison groups. Restriction to 54 transversions gave 8.92 points. All three burials have single 1240k capture profiles. These are checks at other markers in the same intervals. Linkage and imputation limit their independence.

The [within-Ashkenazi comparison](outputs/counts.tsv) yielded 11 of 99 segments at Erfurt, against a mean of 0.30. The other cross-community panels had 18 Turkish and three Moroccan matches. None qualified. At Tàrrega even the shuffled profiles offered no qualifying intersection, including after each relative omission. This comparison has no resolution for a deficit at Tàrrega.

## How independent are the three matches?

An [exploratory check of the partners](outputs/partners.tsv) found three Italian and two Ashkenazi participants. The same Ashkenazi participant occurs in the matches on chromosomes 3 and 5. At most two of the three comparisons can be made without reusing a person. [Omitting that participant](outputs/omissions.tsv) left the chromosome 15 match alone, compared with a mean of 0.024 matches after reassignment. Each of the other four omissions left two matches. This follow-up uses a separate random draw for its null distribution.

Both partners in each pair contributed positively to observed allele agreement, including on transversions. Across the common span on chromosome 3 the modern pair carried opposite homozygous genotypes at three of 345 additional jointly typed markers. All three were transitions. An uninterrupted shared copy across that span would require an explanation such as error or mutation. The corresponding counts were zero of 174 on chromosome 5 and zero of 284 on chromosome 15. Chromosomes 5 and 15 therefore supply two candidates with distinct participants and no observed incompatibilities at the additional markers.

## What could still differ

The [diploid examples](outputs/phase_examples.tsv) show that three people heterozygous at the same markers could carry identical copies or six different copies. More markers and long-range sequence phase could test whether all three people inherited one stretch in common. The current observations leave the ancestral source, the timing of common descent and any direction of migration open.

## Reproduction and source checks

The [design](DESIGN.md), [public inputs](outputs/inputs.tsv) and [quality records](outputs/roster.tsv) accompany the comparison. The Erfurt core comprises 12 people. Seven Tàrrega burials date to July 1348. The additional 11 eastern Erfurt profiles enter the subsequent comparisons. The release assessment, damage, available contamination estimates and reported relatives are retained. A missing estimate supplies no evidence of low contamination.

Run `python3 measure.py` on the staged arrays to check the GRCh37 grid, validate the 560 Erfurt core and 92 Tàrrega intervals against the archived sets and measure agreement at positions outside discovery. `python3 analyze.py` recreates the counts, permutation tests and figure. `python3 verify.py` reconstructs every possible intersection and replays the tests from the tables. The [802 medieval comparisons](outputs/medieval.tsv) include the eastern group for later reuse. The advantage sums use observed alleles, dropping the focal participants from the relevant reference mean.
