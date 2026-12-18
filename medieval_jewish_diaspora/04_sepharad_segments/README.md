# Tàrrega, Erfurt and the Jewish communities of the Mediterranean

**Each of the three people buried at Tàrrega with the Iberian genetic profile shares a candidate DNA segment with someone in each of five modern Jewish samples.** Two of the three were relatives. Keeping either one together with the third person still gives more long-segment sharing than any of the shuffled comparisons in every sample. At positions excluded from the search, the modern people identified as matches also agree more closely with the observed medieval DNA than other members of their communities do.

The evidence for shared ancestry with Jews living in Catalonia in 1348 therefore extends across the Mediterranean. Its geography remains ambiguous. Ashkenazi participants also share long stretches of DNA with the people buried at Tàrrega. The clearest regional difference concerns how often the same modern participants match people buried at **Erfurt**.

![Mean length of Tàrrega matches compared with shuffled genomes, and the proportion of each sample matching Tàrrega or an equal number of Erfurt burials](figures/sharing.png)

[Vector figure](figures/sharing.pdf) · [Study design](DESIGN.md) · [Exploratory comparison](REGIONAL_CHECK.md) · [Methods and reproduction](METHODS.md)

## How much evidence supports the Tàrrega matches?

The [first comparison](../01_sepharad_diaspora/README.md) asked which of two groups within Tàrrega shared more DNA with each modern community. A single person could change the answer. Here we ask whether the matches themselves extend beyond the similarity expected from short stretches of DNA within a population.

We reconstructed all 92 previously reported Tàrrega segments of at least 8 centimorgans (cM) across 325 modern participants. Of these, 49 linked the seven people buried in July 1348 to 30 of the 60 Mediterranean Jewish participants. The table counts people with at least one match in each comparison. A person can match both Tàrrega groups. The final column gives the advantage of the matching partner over other members of the same panel in percentage points of allele agreement, after correcting for agreement elsewhere on the same chromosome.

| Modern Jewish sample | All seven burials | Iberian trio | Western quartet | Total segments | Agreement advantage |
|---|---:|---:|---:|---:|---:|
| Morocco | 7/15 | 3/15 | 5/15 | 10 | 7.27 |
| Algeria, Libya and Tunisia | 8/17 | 4/17 | 4/17 | 9 | 8.07 |
| Italy | 4/10 | 3/10 | 3/10 | 11 | 7.40 |
| Bulgaria | 5/8 | 3/8 | 3/8 | 8 | 6.37 |
| Turkey | 6/10 | 3/10 | 6/10 | 11 | 7.01 |

The [sample audit](outputs/labels.tsv) identified eight Bulgarian-coded records in the original nine-person European Sephardic panel. The ninth record gives Europe as its region and has no qualifying match. Within the combined North African sample, four of five Algerian, one of six Libyan and three of six Tunisian participants had a Tàrrega match. The [counts](outputs/sharing.tsv) describe these small samples.

**Lengths.** We preserved blocks of 1 or 2 cM within each population and shuffled them among participants. For each of the five panels, the actual total length exceeded every one of 399 trials at each block size. The corrected [tail fraction](outputs/continuity.tsv) was 0.0025 at each width. The same held for the Iberian trio and for both ways of retaining one of the relatives, ROQ2 and ROQ13. At a 12 cM minimum, only nine of 60 participants retained a match. Italy, Turkey and the combined Algerian, Libyan and Tunisian sample still passed both continuity checks. Morocco had one segment and Bulgaria had none.

**Direct observations.** Across the 49 intervals the advantage was 7.30 percentage points for 10,280 comparisons at positions outside the search grid and 6.63 points for 1,774 comparisons restricted to transversions. The latter are less susceptible to ancient DNA damage. Repeating the comparison on capture data alone gave 7.17 and 6.70 points. In every panel the direction held after removing the intervals of any single burial, modern partner or chromosome, both for all seven and for the Iberian trio. For the western quartet alone, the Bulgarian transversion result changed sign under omissions. The [agreement estimates](outputs/agreement.tsv) and [decisions](outputs/decisions.tsv) describe groups of intervals. Nearby markers can be correlated, and some of the same reads informed imputation. Individual segments remain candidates.

## Does this distinguish descent through Sepharad?

The seven burials yielded matches in 30 of 60 Mediterranean Jewish participants, nine of 101 non-Jewish Europeans, one of 66 non-Jewish Levantines, zero of ten non-Jewish Moroccans and two of 44 Iraqi, Iranian, Kurdish and Yemenite Jews. **Eleven of 18 Ashkenazi participants also had a match.** Their agreement advantage was 7.79 percentage points. With the Iberian trio alone, the counts were 16 of 60 Mediterranean Jews and four of 18 Ashkenazi Jews. The one-sided probability for the latter comparison was 0.483. Neither Tàrrega sample met the [criterion for a distinctive Mediterranean excess](outputs/specificity.tsv).

The earlier search also missed two [calibration targets](../../medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/diaspora_ibd_qc_gates.tsv). The frequency correlation between the Erfurt core and the wider 27-person Ashkenazi comparison was 0.912 against a target above 0.96. Two European control segments exceeded the 12 cM ceiling. The new checks strengthen the aggregate evidence for long-range sharing. They leave open how much sharing reflects older common ancestry across western Jewish communities.

## Where the regional difference arises

The twelve-person Erfurt core yielded a match for one of 15 Moroccan Jewish participants and nine of ten Italian Jewish participants. To give the two sites equal numbers of burials, we averaged over all 792 ways of taking seven people from Erfurt. The resulting match rates were 3.9% in the Moroccan sample and 78.6% in the Italian sample. The corresponding Tàrrega rates were 46.7% and 40.0%.

We compared each panel's Tàrrega rate minus its Erfurt rate with the same difference among the remaining four panels. The Moroccan contrast was +50.8 percentage points and the Italian contrast −51.9 points. The [permutation tail fractions](outputs/regions.tsv) after adjustment for five panels were 0.0133 and 0.0488. The directions persisted at 12 cM, under both frequency models and through individual omissions. For the Iberian trio alone, the adjusted fractions rose to 0.218 and 0.290. We chose this exploratory comparison after seeing the archived counts. Equal sample sizes leave differences in coverage, relatedness and the likelihood of detecting segments.

A separate [genome-wide comparison](outputs/frequency.tsv) used observed alleles at 90,939 positions outside the search grid. Relative affinity to Tàrrega was 3.65 standard errors above zero for Morocco and 4.81 below zero for Italy. On 15,818 transversions the corresponding values were +0.97 and −1.52, both short of the required magnitude of two. Excluding every candidate interval with either site left the same directions. [No panel met all the genome-wide criteria](outputs/regional_decisions.tsv).

The low Erfurt match rate makes the Moroccan sample look especially close to Tàrrega in a comparison between the two sites. Its Tàrrega rate alone sits near the middle of the five samples. The history of connections to Ashkenaz can therefore change the apparent ranking of connections to Sepharad. These seven people represent one Catalan community. The evidence cannot assign shares of ancestry to the expulsions of 1492, trace a particular family's route or distinguish common ancestors who lived in Iberia from those who lived elsewhere.
