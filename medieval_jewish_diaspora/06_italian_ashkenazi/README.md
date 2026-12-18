# Italian Jews and Ashkenazim share substantial stretches of DNA

**The Italian Jewish sample shared about three times as much DNA per pair with Ashkenazim as the Turkish Jewish sample and about thirty times as much as the Moroccan Jewish sample.** Most of the Italian excess came from segments between 8 and 12 centimorgans (cM). The Italian participants had more matches overall, yet a smaller proportion reached 12 cM than in the Turkish comparison. The lengths leave the timing of contact open.

The [earlier study](../04_sepharad_segments/README.md) found a marked difference in how often Italian and Moroccan Jewish participants matched people buried at Erfurt. Here we compared living people with one another. The Italian excess persists even when we discard every new match that overlaps a previous match to Erfurt or Tàrrega for either person. The two samples thus differ in their connection to Ashkenaz. How much ancestry each derives from medieval Sepharad remains an open question.

![Mean DNA shared with Ashkenazi participants by community and the overlap in predicted counts of longer segments under two histories](figures/sharing.png)

[Vector figure](figures/sharing.pdf) · [Registered design](DESIGN.md) · [Methods and reproduction](METHODS.md)

## How widespread is the connection?

We paired each person in three Jewish samples with the same 18 Ashkenazi participants. The means include pairs with no match. We used autosomal segments inferred to be identical by descent, with a minimum length of 8 cM and an allele check at markers excluded from the search.

| Jewish sample | People with a match | Pairs with a match | Segments ≥8 cM | Reaching 12 cM | Mean cM per pair |
|---|---:|---:|---:|---:|---:|
| Italian | 8/10 | 45/180 | 56 | 6 (10.7%) | 3.07 |
| Turkish | 8/10 | 17/180 | 18 | 4 (22.2%) | 1.05 |
| Moroccan | 2/15 | 3/270 | 3 | 0 | 0.10 |

Eight people in each of the Italian and Turkish samples had at least one match. The Italian participants matched 17 of the 18 Ashkenazi people, compared with 11 for Turkey. The [participant-level permutations](outputs/tests.tsv) gave one-sided probabilities of 0.0145 for the Italian excess over Turkey in total length per pair and 0.00015 for the excess over Morocco. These are secondary comparisons in small panels. In 774 pairs between non-Jewish Italian and Ashkenazi participants, one candidate appeared and failed the additional allele check. Among the 153 pairs within the Ashkenazi sample, 99 segments passed, averaging 6.60 cM per pair across all pairs. The [full table](outputs/totals.tsv) includes the western and eastern Ashkenazi comparisons separately.

One Italian participant accounted for 31% of the Italian total. After removing that person, the mean was 2.36 cM per pair. The largest single pair shared 45.91 cM, or 8.3% of the Italian total. The order Italy, Turkey, Morocco persisted after each [participant, pair, chromosome and overlapping cluster omission](outputs/leverage.tsv). The same order held for both halves of the Ashkenazi sample and under the alternative frequency model. The three Moroccan matches give a particularly uncertain estimate of the population difference.

## How much of this evidence did the medieval comparison already contain?

Of the ten Italian participants, seven had both an Erfurt core match and a living Ashkenazi match. Four had both a Tàrrega match and a living Ashkenazi match. Three matched all three groups. These counts describe the same participants across studies. Since nine of the ten matched someone at Erfurt and eight matched a living Ashkenazi participant, at least seven had to appear in both sets.

The [overlap check](OVERLAP.md) discarded a whole modern segment if it intersected an earlier medieval match for either participant. This removed 18 of the 56 Italian segments and two of the 18 Turkish segments. The [remaining means](outputs/overlap.tsv) were 2.10 cM for Italy, 0.94 for Turkey and 0.10 for Morocco. The difference therefore extends beyond the regions identified in the medieval comparison. Overlap in physical position alone cannot establish transmission of a particular chromosome copy.

## Can we distinguish later contact from older common ancestry?

The primary test asked whether an unusually high fraction of the Italian matches reached 12 cM. The Italian proportion was lower than the Turkish proportion. The one-sided permutation probability for an Italian excess was 0.893. The Moroccan sample fell short of the ten segments required for this comparison. The [measurement checks](outputs/capture.tsv) recovered 923 of 1,000 inserted 10 cM segments at the 8 cM threshold and 988 of 1,000 inserted 16 cM segments at the 12 cM threshold. A segment exactly at the cutoff was much easier to miss. The simulations account for that difference.

The reference history assumes that the populations separated 35 generations ago. Given 56 detected segments, it predicts a 13.1% chance of seeing at least six reach 12 cM. Allowing 15% of lineages to enter the Ashkenazi population when traced back 20 generations raises this probability to 43.0%. These probabilities describe outcomes under assumed histories. They give no probability that either history actually occurred.

In simulated samples with that later contact, the length test recognized the excess in only 1,550 of 10,000 trials under the reference assumptions. Across the [other background assumptions](outputs/scenarios.tsv), detection ranged from 6.9% to 44.7%, below the 80% criterion. With so few matches, the absence of an excess of long segments gives little evidence against later contact.

### Why the number of matches matters

Conditioning on 56 segments sets aside the amount of sharing. In an [exploratory calculation](COUNTS.md), the older histories with the original range of ancestral population sizes predicted 1.4 to 33.8 Italian–Ashkenazi matches, below the 56 observed. Some later-contact scenarios reached that scale. So did older histories with a much smaller ancestral population. For instance, at a separation of 35 generations, changing the ancestral effective size from 2,000 to 425 raised the expected count from 12 to 55.

The [absolute predictions](outputs/absolute.tsv) also missed an important control. The original models predict 38–44 segments of at least 12 cM within the Ashkenazi sample. We observed 16. The assumed population sizes and founder history therefore give an unreliable scale for estimating migration from counts. The strongest finding is the extent of Italian–Ashkenazi sharing across people and chromosomes. Earlier common ancestry, later exchanges between communities and combinations of the two remain viable.
