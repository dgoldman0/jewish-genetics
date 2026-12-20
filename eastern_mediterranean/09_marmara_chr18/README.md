# A shorter chromosome 18 resemblance between Zeytinliada and İznik

**The woman buried at Zeytinliada and the infant at İznik resemble each other unusually closely over the first 5.25 centimorgans (cM) of the original match.** The resemblance held up when we changed the markers and the reference population. One well-covered position inside those 5.25 cM still conflicts with continuous inheritance. We found no convincing third carrier among the 39 other Anatolian people we tested, including a boy from the woman's cemetery.

The result strengthens the case for a short stretch of shared ancestry within Ottoman Marmara. Its length and the date of any common ancestor remain uncertain. The [original 10.5 cM call](../08_iznik_infant/README.md) remains unreliable, so the earlier sixth- and seventh-degree pedigree fits supply no defensible degree for this pair. The Jewish kinship network stays unchanged.

## Three burials in Marmara

The three calibrated radiocarbon ranges overlap from 1515 to 1635 CE. The two sites are about 163 km apart in a straight line, calculated from the [survey coordinates](../02_historical_search/outputs/people.tsv). The three people could have lived at the same time or generations apart.

| Person | Burial | Age at death | Direct date, calibrated CE |
|---|---|---|---|
| Woman, I14820 | Zeytinliada ZK-77 | 30–35 years | 1479–1635 |
| Infant, I14844 | İznik-Yenişehirkapı M3b | Infant | 1490–1639 |
| Boy, I14823 | Zeytinliada ZK-59 | About 9 years | 1515–1652 |

The three [burial records](outputs/burials.tsv) agree with [Lazaridis and colleagues, Data S1, rows 776–778](https://doi.org/10.1126/science.abm4247). The source study reported no relatives for these individuals. The three mitochondrial lineages differ. They weigh against a shared unbroken maternal line and leave many other kinds of relationship open. Our [earlier genome-wide comparison](../02_historical_search/outputs/late/direct/pairs.tsv) returned no qualifying joint match among the three. This study asks a narrower question about a location first identified in the sequencing reads of the woman and infant.

## Why the shorter resemblance deserves attention

The previous scan used markers spaced apart to reduce the influence of tightly linked variants. The set it chose missed ten positions where the two people appeared to carry opposite alleles on both copies of the chromosome. Nine of those conflicts lay in the second half of the proposed match.

We first repeated the analysis with two nonoverlapping marker sets. Then we changed which positions the scan kept **256 times** with each of two reference populations. Positive scores favor one shared chromosome copy over the estimated genetic background. Each draw reuses the same molecules.

| Chromosome 18 interval | Positive draws with mixed references | Positive draws with Anatolian references | Conflicting genotypes among positions called in both people |
|---|---:|---:|---:|
| 49–54.25 cM, first half | 243 of 256 | 238 of 256 | 1 of 210 |
| 54.25–59.5 cM, second half | 10 of 256 | 3 of 256 | 9 of 342 |
| 49–59.5 cM, full length | 76 of 256 | 66 of 256 | 10 of 552 |
| 51.25–54.25 cM, strongest shorter interval with mixed references | 249 of 256 | 245 of 256 | 0 of 128 |

The [first half](outputs/spacing.tsv) also favored sharing on transversions alone in 234 of 256 mixed draws and 205 of 256 Anatolian draws. Transversions are less sensitive to common ancient DNA damage. The conflicting position at 50.2185 cM remains important. All 16 reads in the woman carried C and all 14 in the infant carried T at [position 28,748,936 on GRCh37](../08_iznik_infant/outputs/zeytinliada_18_49.0_59.5/conflicts.tsv). Until that difference has an explanation, we cannot trace one uninterrupted chromosome copy through the first half.

### How often does this happen elsewhere in these two people?

For each reference population we took the lower of the two marker-set scores. This makes a high score on one set insufficient. The first half scored **+2.86** with the mixed reference and **+5.50** with the Anatolian reference. No corresponding first half in [304 other nonoverlapping regions](outputs/windows.tsv) scored as highly in either comparison.

We already knew which half looked interesting. In a [further check](SLIDING.md), we let a stretch of the same length begin every quarter centimorgan elsewhere in their genomes. Of [13,389 eligible starts](outputs/sliding.tsv), eight reached the mixed score and none reached the Anatolian score. The starts overlap, both references use the same pair, and we selected this pair and region in earlier searches. This comparison shows where the observed agreement stands within these two genomes. It gives no probability that the people were relatives.

Allowing the search to choose **both length and location** changed the answer. With mixed references the highest score came from 51.25–54.25 cM, a [3 cM interval without any observed conflicts](outputs/conflicts.tsv). With Anatolian references the search chose the entire first half. For the 3 cM interval, three of 216 density-matched control regions scored at least as well in the mixed search and 12 of 218 did so in the Anatolian search. The latter score of +2.71 fell just below the [registered regional threshold](outputs/read_scores.tsv) of +2.92. The evidence for unusual agreement is more consistent than the estimate of where it begins.

The [recovery experiments](outputs/insertions.tsv) explain part of that uncertainty. We simulated a shared copy at the observed depths and required the search to exceed the empirical threshold and locate at least half of both the simulated and recovered lengths. At 1% read error it succeeded in 1,796 of 2,048 trials (87.7%) for the original first half. For a 3 cM insert it succeeded in 1,031 of 2,048 trials (50.3%) at the left boundary and 1,585 (77.4%) near the center. The model simplifies linkage and correlated errors. These are measures of detection power under particular assumptions.

## Did the boy or anyone else carry the same alleles?

The [later Anatolian panel](outputs/people.tsv) contains 41 people. We used the woman and infant to predict which alleles a shared chromosome would have to carry wherever their genotypes allowed one answer. We compared those predictions to the archived single alleles of the other 39 people. We estimated frequencies separately from 31 earlier Anatolian family representatives and repeated the test with 46. The boy contributed to neither reference.

The two focal genomes supplied [68 usable predictions](outputs/assignments.tsv) for the first half under the primary reference. Only one predicted allele had an estimated frequency of 20% or less. Common alleles can match by chance. Our registered test required agreement across both halves of each tested interval and on transversions, as well as a score unusually high for the best of a regional group.

| Interval | Other people with enough markers | Boy's rank by normalized score | Boy's log likelihood ratio | Highest eligible log ratio | Threshold from regional searches elsewhere |
|---|---:|---:|---:|---:|---:|
| First 5.25 cM | 34 of 39 | 22 of 34 | −3.85 | +4.02 | +7.84 |
| Selected 3 cM | 18 of 39 | 2 of 18 | −0.34 | +1.20 | +7.09 |

The boy matched 33 of 40 predicted alleles on the 3 cM stretch. His [score](outputs/regional.tsv) favored sharing in its first 1.5 cM (+2.05) and background in the second (−2.39) and on transversions (−1.13). With the expanded reference he ranked fifth of 26, with a score of −0.93. His high initial rank reflects how few other people agreed closely. He also scored at least as well in [30 of 110 other eligible searches](outputs/priorities.tsv) of this type.

Nobody with enough markers passed the regional checks. The shorter stretch left 21 of the 39 people below the primary coverage requirement. Even for a simulated carrier with the boy's coverage, only [1,083 of 2,048 trials](outputs/sampling.tsv) produced positive evidence in both halves and on transversions there. The absence of a third match has limited force.

## Historical implication

The woman and infant retain an unusual local resemblance across two sites in Ottoman Marmara. A common ancestor further back than the pedigree models can resolve could account for a short inherited stretch. A pattern of alleles widespread in the region could do so too. The present evidence gives us no way to place these two people in a specific family, infer their community affiliations or carry the separate Erfurt chromosome 19 observation into Anatolia.

The most informative next evidence would come from the original sequencing molecules around the disputed position and from bases between the tested markers in the woman and infant. That comparison could distinguish an error at an individual marker from a genuine interruption in the agreement. The saved counts cover the panel positions on chromosome 18. The intervening bases remain unexamined.

The [reproduction guide](REPRODUCTION.md) documents the inputs, decisions, calibration and two complete executions.
