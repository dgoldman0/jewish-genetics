# Historical kinship around the eastern Mediterranean

The subsequent [read and pedigree study](../03_interval_validation/README.md) supports distant kinship at Sveta Ana and finds local similarity on chromosome 9 at Tell Qarassa North. The account below preserves the evidence available from the initial search.

**Two local pairs merit further study. Neither extends the medieval Jewish network.** In Syria the original investigators had already noticed how similar two people buried at Tell Qarassa North were. In Croatia an earlier genome-wide test classed two women at Sveta Ana as unrelated. Both pairs repeatedly shared stretches of DNA under our test. More distant kinship could account for this combination of results. The available comparisons leave room for background sharing, especially in Syria.

The geographic result is clearest for 1000–1850 CE. We tested shared segments directly in all 8,154 eligible pairs, including 3,562 between eastern burials and the medieval Jewish samples and 3,607 between distinct eastern settlements. No pair in either group passed. Bypassing the initial screen recovered a known local pair in Anatolia and brought the two Croatian women to attention. It left the geographic result unchanged.

## What the wider search covered

We kept the [pilot](../01_ottoman_palestine/README.md) as a reference and searched the full [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) (AADR) v66.p1 annotation. This recovered a medieval burial from Klakar missed by the earlier country list under the spelling Bosnia-Herzegovina. The expanded 1000–1850 CE group contains 89 eastern people, up from 54. The western comparison remains 32 people from Erfurt, seven from Tàrrega and two from Norwich. The [coverage table](outputs/coverage.tsv) gives every geographic field, including those with no eligible records.

| Search by archive mean date | Anatolia | Balkans | Levant | Egypt | Nubia | Western comparison | Pairs scored | Eastern or Nile comparisons with the West |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000–1850 CE | 41 | 36 | 12 | 0 | 0 | 41 | 8,154 | 3,562 |
| 1–1850 CE | 90 | 235 | 26 | 0 | 0 | 41 | 75,319 | 13,930 |
| 1–1850 CE with Kulubnarti | 90 | 235 | 26 | 0 | 59 | 41 | 99,253 | 16,119 |

The rows overlap. The geographical categories describe burial locations. The first two columns use present-day Turkey and the Balkan countries listed in the [design](DESIGN.md), including Greece and its islands. Of the 235 people in the Balkan group, 198 came from present-day Croatia or Serbia. Extending the dates added many people who lived centuries before the western samples. A count of possible comparisons therefore overstates the opportunity to find close relatives. No eastern or Nubian comparison with the western sites reached the initial threshold in any fit. Only the 1000–1850 CE group received a complete direct segment search.

For Ottoman Palestine the available evidence still comes from one family. [Ullinger and colleagues](https://doi.org/10.1086/720748) describe two sisters at a Bedouin cemetery at Tell el-Hesi dated 1600–1800 CE. AADR assigns them 1400–1700 CE. The same chromosome 1 interval passed all 20 selections in each panel. We checked all 252 usable comparisons between the sisters and other people in the later panel, including 80 with the medieval Jewish samples. None yielded a recurrent interval. These two burials cannot establish the ancestry of the area's Jewish communities.

**Egypt remains unsampled for this test.** The four Egyptian records in the [inventory](outputs/people.tsv) have mean dates before 1 CE. One date range reaches 23 CE, yet the release marks that genome critical and both upper X-contamination estimates exceed 5%. The [Abusir el-Meleq study](https://www.nature.com/articles/ncomms15694) has a broader mitochondrial series than its three nuclear genomes, the [Old Kingdom genome](https://www.nature.com/articles/s41586-025-09195-5) is much earlier, and the published [Romano-Christian Dakhleh burial](https://www.mdpi.com/2073-4425/8/10/262) supplies mitochondrial evidence. The separate Nile Valley comparison includes 59 of 66 people from two cemeteries at [Kulubnarti in Sudan](https://www.nature.com/articles/s41467-021-27356-8). One failed the release criterion and six failed the base composition check. Those burials answer a question about medieval Nubia. Egyptian connections remain open.

## Where the screen lost relatives

The first test asks whether a pair differs at unusually few sites across the genome after allowing for shared population background. A second test looks for overlapping segments using all markers and transversions, which are less susceptible to characteristic ancient DNA damage. The stability test requires at least 11 of 20 marker selections to cover the same 12 centimorgans. A centimorgan measures genetic distance. Repeating marker selection tests dependence on which positions we read from the same genomes.

The [archive comparison](outputs/comparisons.tsv) uses every scorable pair explicitly linked by master identifier in the family annotations. For example, the archive lists three relatives of the Romanian individual ASZK-1 at two sites in Hungary, outside the registered geography. Those comparisons fall outside the denominator. The last column includes direct checks of all listed relatives missed by the first step.

| Panel | Archive pairs | Selected initially | Stable after initial selection | Stable with direct checks |
|---|---:|---:|---:|---:|
| 130 people | 13 | 12 | 12 | 13 |
| 392 people | 38 | 34 | 31 | 34 |
| 451 people | 53 | 46 | 32 | 36 |

Equal totals can conceal changes in the people identified. In the 392-person panel, three of the initial 34 failed later checks. Direct testing recovered three of the four initially missed pairs, at Trogir and Hvar in Croatia and Ej-Jaouze in Lebanon. In the largest panel, all seven initial misses belonged to the archive's less precise 2.5d category. Four recovered on direct testing. Among the 21 first-degree pairs, all reached the segment test and 19 passed stability. These are overlapping, previously ascertained families. They provide a check on losses at each step, with no independent estimate of error rates.

One failure deserves particular attention. The Kulubnarti brothers I6138 and I6331 shared a baseline interval on chromosome 3. The priority sampler retained a common 12 centimorgans in zero of 20 draws. The alternate sampler, which controls marker density, did so in 18. Only three of 15 archive-listed pairs at Kulubnarti passed the priority test even after direct checks. That makes a negative result in this group especially difficult to interpret. The [control results](outputs/review.tsv) preserve both votes.

## How much the self-nesting scan helped

The regional screen already estimates nested groups from the genetic data. It learns splits on one chromosome set, validates them on a second and scores the third, rotating the sets. We ran the original nested screen separately and compared it with a single group and with the additional regional correction along the genome.

| Panel | Single group | Nested groups | Nested groups with regional correction | Decrease in mean held-out prediction error from nesting |
|---|---:|---:|---:|---:|
| 130 people | 17 | 14 | 14 | 0.95% |
| 392 people | 44 | 40 | 40 | 1.01% |
| 451 people | 1,082 | 56 | 55 | 18.09% |

The counts are initial selections. The [prediction measure](outputs/prediction.tsv) is the arithmetic mean of three held-out root mean square errors for all markers. Adding Kulubnarti exposed a substantial limitation of a single background. It selected 1,028 of 1,571 usable pairs within that one site. The hierarchy learned four terminal groups in every chromosome rotation and reduced that count to 15. Neither the number of groups nor the country labels entered as prior requirements.

Two regional selections between different eastern settlements warrant a chronology check. The Romanian individual ASZK-1 dates to 406–534 CE. The comparison with Ploieşti-Triaj in Romania (991–1025 CE) failed the allele-direction check. In the largest panel, a comparison with Kalehöyük in Turkey (1400–1600 CE) also reached the initial threshold and failed to yield a qualifying joint interval. Their widely separated dates further weaken a close-family interpretation. Conversely, the stable pair labelled Gardun and Gardun-Tilurium comes from two locations about 0.6 km apart in the same Croatian settlement. The archive already records their relationship.

In the largest panel the two alternatives added 1,027 distinct checks beyond regional selection. Only the annotated Çapalıbağ pair I20327 and I20329 passed stability among those additions. Their normalized mismatch ratio of 0.952 narrowly missed the regional limit of 0.950. The same pair passed the regional screen in the pilot and the 392-person fit. Changing the panel changes both the marker mask and the estimated background. [Previous decisions](outputs/changed.tsv) and [fixed-interval repeats](outputs/recurrence.tsv) distinguish a lost selection from a lost interval. In the 451-person panel, 36 of 37 earlier recurrent pairs still supported their original interval.

## Two local leads and the possibility of false positives

A pair can share a stretch inherited from an ancestor outside the range of a close-kin test. A small community can also preserve long stretches among many members, and imperfect background estimation can make them appear exceptional. Across thousands of pairs some will show unusual sharing by chance. The two source comparisons below address what was known about these people before the search.

### Sveta Ana, Gornji Kosinj, Croatia

The two women from graves 23 and 25, I35095 and I35010, have a contextual date of 1000–1200 CE in [Olalde et al., Data S2, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10752003/#_adsm93_) and 1000–1250 CE in AADR. Both records use Twist capture and pass the release and composition checks. The study's READ test for close kin, described in its [methods](https://doi.org/10.1016/j.cell.2023.10.018), classified this pair as unrelated in Table 4, row 1117. Their normalized difference was 0.9802, the lowest among the 14 pairs classed as unrelated at the site. The one lower value among [all 15 comparisons](outputs/sveta_ana.tsv) belonged to the documented mother and son in graves 17 and 1. Both tests used data from the same source.

Only the direct search found the women's interval. The same chromosome 4 window at 80.22–92.22 centimorgans received 15, 11 and 12 priority votes across the three fits. The alternate density procedure gave the pair 5, 17 and 18 votes at its own best windows. In the 392-person fit, the pair differed at 9.8% fewer positions than the model expected on chromosome 4 and 2.1% fewer across the other 21 chromosomes. The corresponding deficits on transversions were 11.3% and 2.5%. The signal concentrates on one chromosome, and its sensitivity to marker choice makes this the more marginal of the two leads.

### Tell Qarassa North, Syria

The [excavation and genetic study](https://www.nature.com/articles/s42003-022-03508-4) places the burials in southern Syria. AADR lists a northeastern locality and coordinates for the same two identifiers. The inventory preserves those fields for audit. We follow the excavation report for location and withhold distances from those coordinates. The country, pair membership and genotype calculations are unaffected. Direct dates are 666–768 CE for syr005 and 665–766 CE for syr013. Both are shotgun records. The release lacks summary damage and mitochondrial match fields for these rows. The authors examined damage and reported low contamination with four methods.

The authors compared differences between the two people with differences between two sets of reads from each individual. They found little evidence of close kinship and described low diversity and extensive runs of homozygosity in syr013. In the 392-person fit we found overlapping intervals on chromosomes 6, 8 and 9. With Kulubnarti included, the supported chromosomes were 1, 6 and 9. The fixed chromosome 9 window at 76.05–88.05 centimorgans received 19 and 20 priority votes. On the remaining 19 chromosomes the pair still differed at 6.1% fewer positions than expected, or 7.6% fewer on transversions, in the 392-person fit. That broad excess leaves the population background particularly important here.

### How much do the comparisons settle?

We applied the [matched comparison](BACKGROUND.md) from the cross-site study. We compared the length retained over repeated selections with that of pairs of similar genetic background and coverage, keeping inferred families separate. In the 392-person fit, none of the 33 reference pairs for Sveta Ana or 37 for Tell Qarassa retained as much shared length as the respective target. Only one Croatian comparison came from the same cemetery. The Syrian comparison set contained no other pair of people both buried in Syria. The [ranks](outputs/background.tsv) describe selected pairs against limited reference groups. They cannot estimate the false-positive rate across the search.

The Croatian result merits a check of the chromosome 4 segment with independent methods. For Tell Qarassa, other burials from the same community would be particularly informative. If comparable pairs share these stretches as often, the case for a recent family connection weakens. For both pairs, any pedigree inference needs evidence beyond the repeated use of these genotypes.

## Implications for the network

The strongest evidence for combining methods comes from the identified relatives that direct testing recovered. In the later panel we also had a way to ask whether the same filter hid geographic links. Across 7,169 usable comparisons between eastern settlements or between eastern and western samples, even the direct test found no qualifying interval. The established Tàrrega–Erfurt comparison still passed, as did the two Erfurt parent–child controls. This supports retaining a broader review step for missed pairs. It leaves direct connections eastward and the question of Egyptian coverage unresolved. No pair entered the network.

The [reproduction notes](REPRODUCTION.md) describe the registered steps, public sources, audit tables and checks. All results concern historical samples.
