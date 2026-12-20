# The man in Erfurt grave 5 and the woman from Zeytinliada

**The two people resemble each other unusually closely on part of chromosome 19. The evidence for a family relationship is much weaker.** The original search suggested a continuous match of 30 centimorgans (cM). A reconstruction using the sequencing reads found excess agreement in both halves, yet recovered no stretch of at least 8 cM anywhere on their 22 autosomes. The genome-wide result favors background sharing over a close pedigree. A shorter inherited stretch remains plausible.

A second person at Erfurt helped us ask a more specific question. If all three inherited the same chromosome copy, the woman from Zeytinliada should resemble each of the two people at Erfurt across the same stretch. We recovered the match within Erfurt and found a striking resemblance to some of the reconstructed alleles in Anatolia. The direct comparison between the two women weighs against a common copy spanning the interval. **The connection to Ottoman Anatolia remains a lead. The Jewish kinship network stays unchanged.**

## The people and the dates

In grave 5 of Erfurt's medieval Jewish cemetery, excavators found a man estimated to have been 45–60 years old. His sample, I13870, has no individual radiocarbon determination. The public archive assigns 1250–1400 CE from other burials at the site. The excavators considered the possibility that this section belonged to the community that resettled after 1349. The radiocarbon evidence also permits earlier burials. The other Erfurt sample, I14741, comes from a young woman aged about 16–20, directly dated to 1285–1389 cal CE. The excavation register notes a possible stray find. See [Waldman and colleagues, Data S1, pp. 4–5 and Data S2, Table 1](https://doi.org/10.1016/j.cell.2022.11.002) and the [three burial records](outputs/burials.tsv).

About 1,748 km away at Zeytinliada, near Erdek on the Sea of Marmara, the woman recorded as ZK-77 was about 30–35 years old. Her sample, I14820, carries a Byzantine group label in the source table. Her direct radiocarbon date places her in **1479–1635 cal CE**, during the Ottoman period. On the recorded ranges, even the latest end of the man's contextual dates precedes her earliest date by 79 years. The archive's representative dates of 1325 and 1560 CE give a separation of 235 years. The actual number of generations remains unknown. See [Lazaridis and colleagues, Data S1, row 776](https://doi.org/10.1126/science.abm4247) and the [survey comparison](outputs/prior.tsv).

## What remained of the 30 cM match?

The [eastern search](../04_erfurt_connections/README.md) used one sampled allele from each person at each position. We reproduced its chromosome 19 call at 53.5–83.5 cM, the slightly longer call at 51–83.5 cM with Anatolian reference people alone, and the absence of a call using transversions alone. Excluding the second Erfurt family from the mixed reference still yielded 30 cM. The [survey of 2,042 people](../../diaspora_survey/README.md) had also examined the pair. Its joint test yielded no segment.

Pooling the available reads lets us consider evidence for both copies of a person's chromosome. The [score for one shared copy](outputs/scans.tsv) fell from +11.90 with the sampled alleles to +6.67 with the reads. Both halves contributed, at +3.42 and +3.25. These are sums of log likelihood ratios, with positive values favoring a shared copy. The pooled reconstruction found no qualifying stretch even with a lower entry cost, wider marker spacing or either alternative reference. The man had so few reads that **there was no position in the interval with a confident diploid genotype in both people**. A search for opposing homozygotes therefore had no power here.

To see how often a genuine copy would survive this coverage, we simulated the same interval with the observed depths and flanking evidence. The result depends strongly on how much of the match we ask the scanner to recover.

| Amount recovered inside the 30 cM interval | Background in 2,048 trials | One intact copy in 2,048 trials |
|---|---:|---:|
| At least 8 cM | 1 | 1,855 (90.6%) |
| At least 15 cM | 0 | 1,837 (89.7%) |
| All 30 cM | 0 | 467 (22.8%) |

The real score exceeded all 2,048 [simulated background scores](outputs/power.tsv). Only 82 of 2,048 intact copies scored as low or lower. The pair was selected for a strong match on these data, and the simulations simplify correlations among nearby markers. The comparison describes an intermediate signal at a chosen location. It gives no search-wide probability of kinship.

Transversions are less sensitive to common ancient DNA damage. They also left 12 of the 60 half-centimorgan bins empty here. The scanner recovered 8 cM in **zero of 2,048** simulated intact copies using transversions alone. This makes the missing transversion stretch uninformative as evidence against sharing. It also leaves a requirement for a continuous match unmet.

### Positions outside the original search

At [discovery markers matched for read depth and substitution type](outputs/markers.tsv), the estimated chance that a random read from each person would differ was 14.2% inside the interval and 16.7% in the exterior comparison. Restricting the comparison to 271 matched transversions gave 10.0% and 14.3%. The smaller set of 95 additional matched markers went the other way, at 5.7% and 4.4%.

Across [592,160 positions outside the full marker panel](outputs/off_panel.tsv), the interval had 1,025 transversion differences per million covered positions, compared with 1,140 in the exterior. Both halves showed a reduction. Part of that difference may reflect variation in the region itself. Where the Zeytinliada woman had enough reads to compare two of her own, her within-person rate also fell, from 960 to 773 per million. The reduction between people therefore has more than one plausible explanation.

## Did the same copy reach Zeytinliada?

An [earlier imputation](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv) suggested that the two people at Erfurt shared 22.0015 cM, entirely inside the proposed Anatolian match. The man had high-confidence imputed genotypes at 64.1% of sites, just below the network's 65% requirement. We kept that rule and used the observation as a testable lead.

The new analysis found a **25 cM Erfurt–Erfurt stretch at 51.5–76.5 cM** in both the reads and the sampled alleles. It overlaps 21.31 cM of the earlier 22.00 cM interval. That gives us direct support for much of the Erfurt resemblance without relying on imputed genotypes. Both measurements draw from the same underlying sequence data.

We then [reconstructed 1,050 candidate alleles](outputs/template.tsv) from the two people in Erfurt alone. At a site where one person has two copies of the same allele, any shared chromosome must carry that allele. We asked how well the Zeytinliada woman matched those predictions compared with 44 other Anatolian people from separate families.

| Observations from Zeytinliada | Sites | Rank with all markers | Rank with transversions | Log ratio for the whole interval |
|---|---:|---:|---:|---:|
| Published single alleles | 827 | 2 of 45 | 1 of 45 | −0.58 |
| Fraction of matching reads at each site | 795 | 2 of 45 | 1 of 45 | −2.83 |
| Published alleles where the man had no call | 463 | 3 of 45 | 3 of 45 | −2.54 |
| Reads where the man had no published call | 440 | 5 of 45 | 3 of 45 | −3.51 |

[Rank](outputs/copy_rank.tsv) asks who most closely resembles the reconstruction after accounting for coverage. The log ratio asks whether the agreement better fits carrying one intact copy or background alone. A person can rank near the top and still fall short of the agreement expected from a carrier. On the woman's reads the transversions favored a copy (+5.10), and the more numerous transitions favored background (−7.93). The first half favored background (−3.71) and the second gave slight support (+0.88). The comparison people have archive observations only, so the read ranks use a different type of observation from those of their peers.

The [last two comparisons](SUPPLEMENT.md) followed the initial ranking. The absence of the man's calls kept these positions out of the original pairwise search. The woman still ranks highly there, especially on transversions. Restricting the assignments to those observed directly in at least one Erfurt homozygote also preserved her high overall rank. Requiring direct support in both left only 160 positions in her reads, including 25 transversions, below the coverage requirements. The positions remain linked, and the imputation used neighboring sites.

The strongest check comes from [comparing all three pairs](outputs/edges.tsv) against the same reference people. Across the 22.0015 cM interval, the read scores were +13.71 for the two Erfurt people and +4.47 for the man and the Zeytinliada woman. For the two women the score was **−16.27**, negative in both halves and on transversions alone (−5.24). At the [off-panel positions covered by all three people](outputs/joint_bases.tsv), all three pairs showed fewer differences overall inside the interval. Only the two women had fewer transversion differences there. These checks give no consistent evidence that one copy runs through all three people. A shorter resemblance, the man's other chromosome copy and common regional variation remain possible explanations.

### A second Marmara comparison

The only person who ranked above the Zeytinliada woman overall was [a male infant from burial M3b at Yenişehirkapı in İznik](outputs/first_peer.tsv), I14844, directly dated to 1490–1639 cal CE. His date range overlaps hers. His strongest agreement came in the first half, where her support was weakest. His second half and his transversions favored background. The [earlier eastern search](../04_erfurt_connections/outputs/intervals.tsv) had also paired this infant with a different Erfurt person on chromosome 15. That separate observation supplies no replication on chromosome 19. The two high ranks in Ottoman-period Marmara are worth retaining as a regional observation. The community affiliation of both people remains unknown.

## What the genome permits us to say about family

We compared [31 pedigree models](outputs/fits.tsv), each with 8,192 simulated histories. The most informative observation was the absence of any reconstructed stretch of at least 8 cM. Its frequency rose sharply with genetic distance.

| Model | Histories with no detected stretch | Percentage |
|---|---:|---:|
| Background | 8,000 of 8,192 | 97.7% |
| First through fourth degree | 0–1 of 8,192 per model | 0–0.01% |
| Fifth degree | 70–111 of 8,192 per model | 0.9–1.4% |
| Sixth degree | 788–814 of 8,192 per model | 9.6–9.9% |
| Seventh degree | 2,414–2,602 of 8,192 per model | 29.5–31.8% |

The ranges cover direct descent and the modeled collateral relationships. The [primary result](outputs/recovery.tsv) weighs against close kinship, especially through fourth degree. Fifth degree is sensitive to the entry cost. Raising it from 10 to 12 admitted fifth-degree models. The single-allele analysis retained the 30 cM hit that originally led us here and favored a distant connection over its background model. Of 484 empirical western–Anatolian comparisons, only 15 yielded any stretch and two reached 30 cM. Selection and a small number of such examples limit that calibration.

Background, sixth- and seventh-degree relationships and two combinations of distant connections all received a compatibility score of 1.0 under the primary procedure. So many simulations had the same zero summary that the 64th nearest example was identical to the observation. All 512 [held-out background examples](outputs/confusion.tsv) also passed the full sixth- and seventh-degree tests. These ties leave us unable to assign a distant degree. All five [documented family controls](outputs/matched.tsv) fit at least one model in their recorded range when we used each pair's own observed markers. Those families have much larger signals than this pair.

The network gives this lead a more precise historical meaning. We can follow much of the proposed chromosome stretch between two people buried at Erfurt. We can also identify positions where the woman in Ottoman Marmara resembles that reconstruction unusually closely. We cannot yet trace the same inherited copy between the two places, infer a route of movement, or place the woman in a Jewish family. A person of intermediate date carrying the same alleles across both halves would give the next comparison a specific prediction to test.

The [reproduction guide](REPRODUCTION.md) describes the input checks, scoring, controls, simulations and independent repeat of the calculations.
