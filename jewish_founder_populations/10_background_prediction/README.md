# Can the other comparisons predict Italian Jewish–Ashkenazi sharing?

**The amount of sharing remains difficult to explain by early separation followed by isolation, even with chromosome 4 set aside.** A model with separation in 900–1200 CE can produce the numerous shorter matches. Models with later contact more often produce an exceptionally long match. None of the six histories reproduces the full pattern well enough to date the separation.

## What improved

The [first population study](../08_italian_ashkenazi_dates/README.md) overpredicted sharing within the modern Ashkenazi sample. We fitted the demographic background using odd-numbered chromosomes and four comparisons. These were the pairs within each of the Italian Jewish, Ashkenazi and medieval Erfurt samples and the pairs linking Ashkenazim to Erfurt. We reserved **all** Italian Jewish–Ashkenazi and Italian Jewish–Erfurt observations. We also reserved chromosome 4 in its entirety.

Of 12,000 simulated backgrounds, we kept the 600 closest to the four measured comparisons and [fixed their values](outputs/frozen.tsv) before predicting the other observations. On the ten remaining even-numbered chromosomes, all six histories passed the [joint check on the controls](outputs/fit.tsv). For example, the modern Ashkenazi pairs had 43 matches on those chromosomes. The six model medians ranged from 39 to 49. These checks use different chromosomes in the same people. The ranges are wide and the demographic parameters remain uncertain.

## Two features of the sample are hard to explain together

The full sample contains 56 matches of at least eight centimorgans across 180 Italian Jewish–Ashkenazi pairs. One match measures 22.93 centimorgans. We counted how often simulated panels reached 56 matches and how often any of the 180 pairs shared a single segment of at least 20 centimorgans anywhere on the autosomes. The last column asks how often a panel showed both features.

| History | At least 56 matches | At least one reaching 20 centimorgans | Both |
|---|---:|---:|---:|
| Isolation after separation in 200–500 CE | 0 | 0 | 0 |
| Isolation after separation in 500–900 CE | 52 | 0 | 0 |
| Isolation after separation in 900–1200 CE | 569 | 17 | 15 |
| Early separation and contact in 900–1200 CE | 0 | 2 | 0 |
| Early separation and contact in 1450–1750 CE | 2 | 88 | 1 |
| Early separation and contact in both periods | 3 | 81 | 2 |

Each row represents [1,800 test panels](outputs/tails.tsv). The frequencies depend on the tested histories, exchange fractions and detection rates. They describe how often these models produced particular observations. They do not give the probability that a history occurred.

![The number of simulations reaching the modern count and the long-segment threshold under each history](figures/comparison.png)

The modern sample still has **53 matches without chromosome 4**. None of 1,800 early-isolation panels reached that count. Separation in 900–1200 CE reached it in 565 panels. Early separation with renewed contact in both periods reached it in three. The two latter histories both passed the joint cross-group fit on 21 chromosomes. The [separate measurements](outputs/forecast.tsv) expose a weakness of the two-contact model. Its central 95% range was 2–33 modern matches, and it typically produced eleven. A single joint distance can obscure a large discrepancy in one comparison.

## Which observation changes the fit?

Chromosome 4 carries three modern cross-community matches and [12 of the 57 Italian Jewish–Erfurt matches](outputs/chromosomes.tsv). The latter span six overlapping groups of intervals and involve five modern and seven medieval people. The longest, at 25.70 centimorgans, lies around 74–102 million base pairs. The [22.93-centimorgan match between two modern participants](../09_chromosome4_network/README.md) lies around 149–170 million base pairs. They occupy different regions and involve different people.

In the [exploratory comparison](outputs/influence.tsv), restoring chromosome 4 only for the Italian Jewish–Erfurt pairs left separation in 900–1200 CE inside the joint fit threshold. Restoring it only for modern pairs left every history outside. Removing just the 22.93-centimorgan modern match from the full panel admitted separation in 900–1200 CE. Removing just the 25.70-centimorgan medieval comparison admitted none. The modern observation has more influence on this particular fit. Its own date remains open.

## How precisely can these samples distinguish histories?

On 21 chromosomes, the method identified the correct history in **41.6%** of simulations from modern cross-group sharing alone and **50.3%** after adding Italian Jewish–Erfurt sharing. With six equally represented alternatives, chance gives 16.7%. The least identifiable history, isolation following separation in 500–900 CE, was recovered in [28.4%](outputs/confusion.tsv) of its panels. The design required 80% on average and 70% for every history.

Some [two-history comparisons](outputs/recovery.tsv) were more informative. Early versus late isolation reached 93.7% recovery. Early isolation versus medieval contact reached 76.9%. Contact in 1450–1750 CE alone versus contact in both periods reached 66.1%. The six histories also failed to fit consistently after combining lengths above 12 centimorgans or restoring chromosome 4. These results support a narrower inference about the inadequacy of long isolation under the tested conditions. They leave the timing, number and direction of contacts unresolved.

The 53 modern matches outside chromosome 4 occupy [41 separate regions across 18 chromosomes](outputs/chromosomes.tsv) after merging every chain of overlapping intervals. A second way of estimating allele frequencies gives 46 matches in 37 regions across 17 chromosomes. The broad distribution makes it hard to attribute the whole result to a single region. The next useful distinction is how often several people carry the same ancestral copy within each region. Counting matches between pairs can make one such copy look like many separate connections.

See the [prediction design](DESIGN.md), [follow-up design](INFLUENCE.md) and [methods and verification](METHODS.md).
