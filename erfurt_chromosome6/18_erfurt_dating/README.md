# How far back can we trace the Erfurt chromosome 6 match?

**The strongest evidence spans 37–41 centimorgans (cM). Its age remains open.** Across all nine reconstructions, four modern Ashkenazi participants carried the same estimated sequence at 488 jointly typed positions in this stretch. At 109 of those positions we can infer which allele a father in medieval Erfurt passed to his son. The modern sequence agreed with all 109. The parents contributed different alleles at eight of them, including five transversions. Those eight positions distinguish the paternal transmission from the maternal one. At the other 101, either parent gives the same prediction.

The boy in grave 50 (I14853) and his mother in grave 19 (I14850) supplied the evidence for [reconstructing the paternal contribution](../../erfurt_family/15_erfurt_transmissions/README.md). The boy's calibrated date range is 1288–1389 CE. His genotype records one transmission from his father. The age of a sequence already present in Erfurt could differ substantially from the time since the four modern copies last shared an ancestor. A single later descendant of an older lineage could account for all four modern copies.

## Why the longer match is uncertain

The [network search](../17_erfurt_phase/README.md) linked B0019 with B0014 and B0210 in a window from 29 to 41 cM and with B0136 from 33 to 45 cM. The overlap defined the 8 cM under study. We reproduced [all six scores](outputs/selection.tsv) for the three pairs. We then extended the region used to estimate which alleles lie together on each chromosome, increasing the marker count from 2,408 to 4,243. In each reconstruction we chose one copy for each person on the original 101 markers and followed that copy across both flanks.

All four people could carry a common allele at every one of the 1,137 jointly typed positions from 33 to 41 cM. This remained true for every pair at positions missing in someone else. Just outside that interval, B0210 and B0136 carried opposite homozygous genotypes at 32.7724 cM. At 41.0283 cM, B0210 differed in the same way from each of the other three. If the calls are correct and the four inherited an unchanged copy spanning the entire interval, these differences [limit its length to about 8.26 cM](outputs/endpoints.tsv). The actual crossovers could be closer together.

The [phase estimates](outputs/localization.tsv) show why even the original 8 cM warrants caution. The first study concentrated on 795 additional markers. Here we also counted the previously available positions, including those used in the search.

| How we estimated the modern copies | Differences among the four copies at 33–37 cM, out of 649 positions | Differences at 37–41 cM, out of 488 positions | Runs agreeing throughout the 795 additional markers |
|---|---:|---:|---:|
| Original region, all 467 participants | 1, 0, 1 | 0, 0, 0 | 3 of 3 |
| Original region, each candidate phased separately with 461 others | 133, 0, 1 | 0, 0, 0 | 2 of 3 |
| Wider region, all 467 participants | 134, 132, 132 | 0, 0, 0 | 0 of 3 |

Each wider run repeated the main discrepancy seen once in the original study. At 132 positions in the first half, the other three copies agreed and the matching allele in B0210 lay on the opposite estimated chromosome. Those positions include 19 of the 115 with an inferred paternal allele. The transversion comparison retained three differences among 17 such positions. An [exploratory check](DIAGNOSTICS.md) located a single change in which copy of B0210 agreed with the other three, between informative markers at 35.82 and 37.49 cM. A statistical phase error could explain this pattern. The runs reuse the same genotypes, so their frequencies cannot tell us which reconstruction is correct.

## Which copies shared an ancestor most recently?

In the two reconstructions with complete agreement across all 1,137 markers, [every one of the 15 possible rooted trees](outputs/topology.tsv) fit the modern flanking markers. They include all three ways to divide the four people into two pairs. B0019's role in all three original comparisons gives us no basis for placing that person on a particular branch.

Adding the boy's inferred paternal copy made the flanks harder to reconcile. With the first difference on each side marking the end of sharing, none of the 105 five-copy trees fit, even with 0.50 cM of latitude at each end. The smallest required allowance was 0.64 cM. Moving the endpoint to the third difference and allowing 0.50 cM admitted all 105 trees. Chance agreement beyond a crossover, uncertain phase and imperfect ancient genotypes can all affect these boundaries. The instability leaves the branching order open.

Two other Erfurt women, I14741 and I14851, share a separately measured 13.74 cM segment across this location. Their genotypes permit the inferred paternal allele at 1,334 and 1,073 positions respectively. [Their estimated copies](../17_erfurt_phase/README.md#how-far-the-evidence-reaches-into-erfurt) disagree with it at many positions. Their segment length measures sharing between the women. Using it to date the modern match would assume that the same copy connects all of them.

## Could a genuine 8 cM match distinguish dates?

We gave the method a favorable test by assuming that an intact copy really did span the selected 8 cM. We simulated 120,000 examples across six sets of assumptions, half for training and half for testing. We used the original marker coverage and, in the main comparison, required the same three pairs to pass the original local search. The [registered criteria](DESIGN.md) required at least 80% balanced accuracy overall and 70% in every class. The percentages below measure recovery of simulated histories. They give no probability for the age of the observed sequence.

| Question in the main test using phased markers | Balanced accuracy | Least well recovered class |
|---|---:|---:|
| Four modern copies, which of 300, 700, 1050, 1225, 1500 or 1750 CE? | 33.8% | 16.8% |
| Four modern copies, before or after the Erfurt boy? | 77.7% | 75.7% |
| Four modern copies, which of three branching patterns? | 64.5% | 62.1% |
| Including the paternal copy, which of the four earlier dates? | 39.4% | 23.0% |
| Including the paternal copy, 300 or 700 versus 1050 or 1225 CE? | 70.8% | 63.8% |

Of 2,000 test families with a common ancestor in 1050 or 1225 CE, the model [assigned 724 to the earlier group](outputs/confusion.tsv). Even with the true crossover distances supplied, balanced accuracy for that comparison was 70.8%. [No tested setting](outputs/accuracy.tsv) met both recovery thresholds. We therefore left the actual copies undated.

## Historical implications

The family at Erfurt gives us a way to recognize a particular pattern in living people. The four modern copies agree most consistently over the second 4 cM, where a small number of informative positions favors the father's contribution. If the modern and medieval copies descend from the same ancestral chromosome across that stretch, their common ancestor lived by the time of the medieval transmission. The evidence permits both an older lineage and a more recent expansion among the ancestors of the four modern participants. It cannot distinguish a Roman origin from an early or high medieval one, identify descendants of this family or establish a migration route.

Independent evidence of which alleles lie together in B0210 would address the uncertainty in the longer match. A securely dated older genome carrying the distinguishing alleles on one copy across both halves could extend the historical record. The measured network and pedigrees remain unchanged.

[Methods and reproduction](REPRODUCE.md) · [Public sources and digests](outputs/inputs.tsv) · [Erfurt burial records](outputs/burials.tsv)
