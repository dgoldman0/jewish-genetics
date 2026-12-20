# The infant from İznik and the Erfurt chromosome 19 match

**The infant from İznik gives us no reliable family link to Erfurt.** He had ranked first among 45 Anatolian people against a chromosome segment reconstructed from two people buried in Erfurt. Once we used his sequencing reads, both halves of that segment favored background sharing. We also tested a separate lead involving a third person at Erfurt and searched for a family connection to the woman buried at Zeytinliada. None of the four comparisons supports assigning him a pedigree in the Jewish kinship network.

## Why two burials in Ottoman Marmara looked promising

The male infant from burial M3b at Yenişehirkapı in İznik, recorded as I14844, dates to **1490–1639 cal CE**. At Zeytinliada on the Sea of Marmara, the woman buried as ZK-77, recorded as I14820, dates to **1479–1635 cal CE**. Their radiocarbon ranges overlap, leaving open the possibility that they lived at the same time. They also occupied the first two places in the [earlier regional comparison](../07_erfurt_zeytinliada/README.md). Two relatives carrying the same stretch of DNA in Ottoman Marmara could have helped us trace a connection to medieval Erfurt. That possibility made their direct comparison especially informative. See [Lazaridis and colleagues, Data S1, rows 776–777](https://doi.org/10.1126/science.abm4247).

In Erfurt's medieval Jewish cemetery, the earlier read analysis identified a match of 25 centimorgans (cM) between the man from grave 5, I13870, and a young woman, I14741. It overlaps an estimated 22.00 cM match reconstructed by filling in missing genotypes. The man's high-confidence coverage was 64.1%, below the network's 65% requirement. We kept that requirement and used the reconstructed alleles to predict what we should see in the infant.

The man in grave 5 and a second man in grave 7 have contextual dates of 1250–1400 CE. The young woman dates directly to 1285–1389 cal CE. Even the latest end of those ranges precedes the infant's earliest date by 90 years. See [Waldman and colleagues, Data S2, Table 1](https://doi.org/10.1016/j.cell.2022.11.002), the [earlier burial records](../07_erfurt_zeytinliada/outputs/burials.tsv) and the [two additional records](outputs/people.tsv).

## What changed when we counted the reads

The archive represents each typed position with one sampled allele. A person can carry two different alleles there, and the reads often tell us about both. We compared the same **808 positions** in the infant twice. The [log likelihood ratio](outputs/same_positions.tsv) for carrying the Erfurt copy changed from **+3.84** with the sampled alleles to **−4.00** with the fraction of reads matching each predicted allele. Positive values favor one intact copy and negative values favor background. The change persisted with the positions held fixed.

Across all 809 positions with usable reads, the infant still [ranked second of 45](outputs/ranks.tsv) against the archived observations for the other 44 people. The first half scored −3.16 and the second −1.47. On transversions, substitutions less sensitive to common forms of ancient DNA damage, he ranked 21st. At the 566 positions where at least one Erfurt person's reads directly supported the predicted allele in a homozygous genotype, he ranked 14th. The rank measures relative resemblance in a particular group. Even the second closest person can fall well short of the agreement expected from a carrier.

We then compared the infant directly with each person. We tested 55.1921–77.1936 cM on chromosome 19 and a separate lead at 40–58 cM on chromosome 15. The two score columns give log likelihood ratios for sharing one intact copy. We selected the second set of markers from positions the first comparison skipped, keeping the same minimum spacing of 0.02 cM. The last column measures how often the primary scan recovered at least 8 cM when we simulated one intact copy at the observed depths, using the nearest half-centimorgan boundaries.

| Person compared with the infant | Chromosome | First marker set | Second marker set | Simulated copies recovered |
|---|---:|---:|---:|---:|
| [Erfurt man, grave 5](outputs/grave5/scans.tsv) | 19 | −4.37 | −3.34 | 1,517 of 2,048 |
| [Erfurt young woman](outputs/erfurt_young/scans.tsv) | 19 | −15.53 | −10.77 | 1,812 of 2,048 |
| [Zeytinliada woman](outputs/zeytinliada/scans.tsv) | 19 | −34.68 | −34.27 | 2,048 of 2,048 |
| [Erfurt man, grave 7](outputs/grave7/scans.tsv) | 15 | +5.52 | −8.19 | 1,735 of 2,048 |

The [primary read scan](outputs/comparisons.tsv) recovered no stretch overlapping any of the four targets. Each chromosome 19 score on the simulation grid fell below all 2,048 simulated intact copies for that pair. The man in grave 5 showed some agreement with the infant in the first half and on transversions. Too few transversions were available to recover an 8 cM stretch in any of his 2,048 trials. The two Anatolian burials gave us much denser evidence. At 25 of 989 positions where we could call both genotypes, the woman carried two copies of one allele and the infant two copies of the other. Their high regional ranks describe different patterns of resemblance to Erfurt.

## The separate Erfurt lead on chromosome 15

The man in grave 7, I13868, died at an estimated age of 30–40 years. We reproduced his original [18 cM match](../04_erfurt_connections/outputs/short.tsv) with the infant using the published single alleles. In the reads, both halves contributed to a positive score. Only 78 of 2,048 [simulated intact copies](outputs/grave7/power.tsv) scored as low or lower, and all 2,048 background simulations scored below the observed value. We selected this interval because of its high initial score, so these comparisons describe a selected region. Outside the marker panel, the pair showed [1,091 transversion differences per million covered positions](outputs/grave7/off_panel.tsv) inside the interval and 1,229 in the exterior. Differences within each person also fell, so local variation could explain some of the reduction.

Lowering the cost of starting a stretch from 10 to 8 recovered 10 cM at 40.5–50.5 cM. The [second set of markers](outputs/reserved.tsv) favored background in both halves. Only 14 positions supported confident genotypes in both people. The data leave a possible shorter resemblance here. They supply little support for the original 18 cM length or for a particular family relationship.

## An unexpected match between the two Anatolian burials

Across all 22 autosomes, the primary scan found just one stretch in the four comparisons. It joined the infant and the woman from Zeytinliada at **49–59.5 cM on chromosome 18**. Its length stayed at 10.5 cM under all three entry costs. The scan lost it with wider marker spacing, an Anatolian reference or transversions alone. If we accept that stretch, the [pedigree analysis](outputs/zeytinliada/fits.tsv) admits several sixth- and seventh-degree relationships and puts background below the compatibility threshold of 0.05, with a score of 0.0237. This single observation accounts for the entire distinction.

Closer inspection changed its interpretation. To avoid counting tightly linked positions repeatedly, the scanner leaves a minimum distance between markers. It used 234 positions here. It skipped all [ten opposing homozygotes](outputs/zeytinliada_18_49.0_59.5/conflicts.tsv) among 527 confidently typed positions on the discovery panel. At five of the ten, both people had at least ten reads. An intact inherited copy requires at least one allele in common at every position. To measure how often sampling and sequencing errors could hide that allele, we [simulated the observed depths](outputs/zeytinliada_18_49.0_59.5/simulation.tsv). **Zero of 2,048 intact copies produced ten or more conflicts** at either 1% or 2% read error. The calculation omits correlated errors and mapping artifacts.

Nine conflicts fell in the second half. There the score changed from +4.41 to −15.80 on the second set of markers. In the first 5.25 cM both sets favored a shared copy (+8.43 and +2.86). That half had [one conflict in 197 positions](outputs/zeytinliada_18_49.0_59.5/markers.tsv), against about six expected from depth-matched exterior positions. At that one position, all 16 reads in the woman and all 14 in the infant supported opposite alleles. A shorter stretch of shared ancestry remains possible. The data give us no reliable length for it. We therefore retain the observation for comparison with future people from the region and leave the proposed 10.5 cM match out of the network.

## What the pedigree tests resolve

For each of the three Erfurt comparisons the primary scan found no stretch of at least 8 cM anywhere in the genome. In 8,192 simulations per model, that happened 7,780–8,083 times under background sharing, at most once per model through fourth degree and 9–106 times per fifth-degree model. Background and several sixth- and seventh-degree models produced enough identical empty results to tie at the maximum compatibility score. The absence of detected stretches weighs against close kinship and gives us little power to distinguish distant kin from background. See the results for [grave 5](outputs/grave5/recovery.tsv), the [young woman](outputs/erfurt_young/recovery.tsv) and [grave 7](outputs/grave7/recovery.tsv).

All five documented families fitted a model in their recorded range under three of the four calibrations. In the [young woman's comparison](outputs/erfurt_young/matched.tsv), a documented Erfurt mother and son narrowly missed the threshold at 0.0449. The controls illustrate how coverage and reference choice can affect a decision even for close relatives. None of these scores gives the probability that two people belonged to the same family.

The infant helps distinguish the resemblance between the two people buried at Erfurt from the much weaker evidence for its continuation into Ottoman Marmara. The strongest new observation concerns two people in Marmara itself, on a different chromosome. Their community affiliations remain unknown. The evidence supplies neither a route of movement nor a family link from Erfurt to either burial.

The [reproduction guide](REPRODUCTION.md) separates the four planned comparisons from the two exploratory checks and records the measurements, simulations and repeated calculations.
