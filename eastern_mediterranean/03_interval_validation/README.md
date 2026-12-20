# Distant kinship at Sveta Ana and a chromosome 9 comparison at Tell Qarassa North

**The women in graves 23 and 25 at Sveta Ana, Croatia, were probably relatives.** Their shared DNA fits a fourth- or fifth-degree relationship through a single family connection. Several pedigrees with two connections also fit. The [historical search](../02_historical_search/README.md) first drew attention to one stretch of chromosome 4. The original sequencing reads support sharing across nine chromosomes.

**At Tell Qarassa North, Syria, the evidence concerns a stretch of chromosome 9.** Outside the original marker panel, the pair had about 30% fewer transversion differences there than in four comparison windows farther away. The result supports local sharing. Recent kinship and older sharing within the population remain difficult to distinguish.

## How a close-kin test and the new result fit together

[Olalde and colleagues](https://doi.org/10.1016/j.cell.2023.10.018) dated both burials to 1000–1200 CE by archaeological context. In their [supplementary data, Table 4, row 1117](https://pmc.ncbi.nlm.nih.gov/articles/PMC10752003/#_adsm93_), the close-kin program READ classified the women, I35095 and I35010, as unrelated. Their genome-wide difference of 0.9802 relative to the study baseline was the lowest of the 14 [Sveta Ana comparisons](../02_historical_search/outputs/sveta_ana.tsv) in that category. The [READ method](https://doi.org/10.1371/journal.pone.0195491) identifies close relatives through the second degree. Distant relatives can have an ordinary genome-wide difference and still share long stretches on individual chromosomes.

Our first genome-wide filter also missed this pair. Direct testing of every eligible pair in the 1000–1850 CE panel recovered an interval of 55.12 centimorgans (cM), a measure of genetic length. It survived the repeated marker tests by a narrow margin in one panel. This made the Croatian finding appear more fragile than the Syrian one.

### What the original reads add

We first checked for positions where the two women could not have carried the same inherited copy. For example, if one woman's two copies both carry A and the other's both carry G, the observed genotypes conflict with sharing at that position. Sequencing and calling errors can produce some conflicts even along a shared stretch.

The [fixed interval check](outputs/conflicts.tsv) used the [public capture reads](https://www.ebi.ac.uk/ena/browser/view/PRJEB66422) of the two women. Expected counts come from positions elsewhere on chromosome 4 matched by read depth, type of base change and earlier use of the marker. The subsets overlap.

| Positions tested across the original 55.12 cM | Comparable positions | Observed conflicts | Expected conflicts |
|---|---:|---:|---:|
| All confident calls | 5,049 | 2 | 150.1 |
| At least ten reads per person | 1,191 | 1 | 32.1 |
| Transversions, less sensitive to ancient DNA damage | 1,147 | 0 | 30.1 |
| Positions outside the earlier 130-person fit | 2,049 | 0 | 8.5 |

Both conflicts fell in the previously selected 12 cM window. There we expected 32.5 among 1,168 comparable positions. Of the 2,049 positions unused in the initial fit, 283 lay outside the original marker grid altogether. The additional positions come from the same two sequencing libraries, one per woman.

We next searched all 22 autosomes without fixing any endpoints. The [reconstruction](outputs/tracts.tsv) recovered a 59 cM stretch from 68 to 127 cM on chromosome 4 that contained the entire original interval. In total, 12 stretches of at least 8 cM covered **253.5 cM**. Ten reached 12 cM. Removing all of chromosome 4 leaves 179.5 cM on eight other chromosomes.

The [transversion scan](outputs/scans.tsv) found ten stretches totaling 228 cM, of which 205.5 cM overlapped the main reconstruction. The longest covered the full original interval. Changing the spacing, the reference group or the cost of starting a segment gave totals from 245.5 to 271 cM. The test for two shared copies found no qualifying stretch. Exact endpoints and some shorter calls vary across tests.

### Cemetery comparisons and family relationships

Using one archived allele per person at each position, the [same scan](outputs/single.tsv) recovered 135.5 cM for the two women. The known mother and son shared 3,114 cM. The other 13 cemetery pairs shared at most 28.5 cM. Among 990 comparisons between 45 people from other Croatian sites, 33 had at least one qualifying stretch and the largest total was 52.5 cM. Those samples differ in date, locality and coverage. Only the two women had a full read-based reconstruction in this study.

We simulated 8,192 pairs under each of [31 models](outputs/fits.tsv) using the women's observed marker spacing and depth. We compared the total length above each of the two reporting thresholds, the number of stretches of at least 12 cM and the longest stretch. All six read-based comparisons retained the same single-connection degrees at the registered compatibility threshold. Each allowed a direct ancestral line, descent through an ancestral couple or descent through one shared ancestor on separate branches, in each case at degree four or five. First cousins once removed and second cousins are examples of the two degrees through a shared couple. The contextual dates give too little information to assign generations.

Seven models with two collateral connections also fit the main reconstruction. The degree combinations were 4 and 6, 4 and 7, 5 and 5, 5 and 6, 5 and 7, 6 and 6, and 6 and 7. The background model fit poorly. None of its 4,096 calibration pairs lay as far from the simulated reference distribution as the observed pair. Selection for a long segment, the modest reference group and local population history limit how far this comparison generalizes. It gives no false-positive rate for the original search.

The [simulation cross-check](outputs/confusion.tsv) shows how much pedigrees overlap. Of 512 simulated pairs of first cousins once removed, 252 also fit the second-cousin model. In the other direction 286 of 512 simulated second cousins fit the first-cousin-once-removed model. Compatibility measures agreement with a model. It gives no probability that the women occupied a particular place in a family tree. The single-allele data alone also admitted some more distant relationships. For the [recorded mother and son](outputs/controls.tsv), only the parent–child model passed.

## Evidence for sharing at Tell Qarassa North

The [excavation and genetics report](https://www.nature.com/articles/s42003-022-03508-4) describes two young people buried close together in southern Syria. Their calibrated dates overlap, 666–768 CE for syr005 and 665–766 CE for syr013. The authors found low genetic diversity and long runs of homozygosity in syr013. Their genome-wide test gave little evidence of close kinship. The published mean depths differ substantially, 0.16× for syr005 and 6.15× for syr013. Most positions in syr005 therefore lack enough reads for the Croatian genotype test.

The [original comparison](outputs/syria.tsv) asks whether the two people differed unusually little at positions outside the marker panel. At each position we compared a read from each person and, separately, two distinct reads from syr013. The second measure helps interpret changes in the first as the amount of variation within one person changes along the chromosome. We averaged over the possible draws at each site. The ratios below divide the between-person measure by the within-person measure.

The selected 12 cM window and its immediate left neighbor gave very similar transversion ratios. All three windows lie within both of the original broad calls. We therefore [specified four more comparisons](SYRIA_CONTROLS.md) outside those calls, using the same libraries and filters. The [results](outputs/syria_exterior.tsv) include invariant positions and exclude the full chromosome 9 marker panel.

| Chromosome 9 window (cM) | Comparable positions | Between people per million | Within syr013 per million | Ratio |
|---|---:|---:|---:|---:|
| 16.05–28.05 | 921,905 | 504 | 362 | 1.39 |
| 28.05–40.05 | 882,369 | 399 | 347 | 1.15 |
| 64.05–76.05 | 1,224,587 | 364 | 351 | 1.04 |
| **76.05–88.05** | **1,183,197** | **279** | **270** | **1.03** |
| 88.05–100.05 | 1,320,831 | 268 | 209 | 1.28 |
| 112.05–124.05 | 955,036 | 403 | 212 | 1.90 |
| 124.05–136.05 | 1,338,298 | 321 | 184 | 1.74 |
| Four exterior windows pooled | 4,097,608 | 398 | 266 | 1.50 |

All rates in the table are expected transversion differences per million comparable positions. The rate between people in the selected window was below all four exterior values. Requiring at least six reads in syr013 gave 274 differences per million in the selected window and 396 in the exterior pool. The within-person rates at that depth were both about 268. Including every type of base change gave much closer ratios of 1.455 and 1.471 at the original depth threshold. The clearer result depends on restricting the comparison to changes less susceptible to ancient DNA damage.

The pooled comparison conceals substantial local variation. In a [separate count using only syr013](outputs/syria_diversity.tsv), positions with multiple reads of each of the two base classes declined from 321 per million in the left neighbor to 144 in the selected window and 26 in the right neighbor. Low diversity continued into both exterior windows to the right. The right neighbor illustrates the problem. The pair differed even less there than in the selected window, yet the ratio rose because variation within syr013 fell more sharply. The evidence favors a local resemblance that extends beyond the selected window. Its age and frequency in the community remain unresolved. Only portions of chromosome 9 were tested in the [public sequencing alignments](https://www.ebi.ac.uk/ena/browser/view/PRJEB38008). We assign no pedigree degree to this pair.

## Implications for the search

The [earlier screen](../02_historical_search/README.md) gave the Syrian window 19 and 20 votes out of 20, compared with 15, 11 and 12 for the Croatian window in the three panels. Those votes measure repeatability when we vary the markers. The Croatian relationship became clearer because we could examine both copies in the original reads and recover sharing on other chromosomes. A modest vote count can justify follow-up when the initial filter misses a pair. A high vote count on its own cannot tell us how recently two people shared ancestors.

Both findings concern pairs buried locally. The findings give no evidence of a connection to the medieval Jewish samples or of Jewish affiliation. The network remains unchanged.

The [reproduction notes](REPRODUCTION.md) give the public inputs, read filters, comparison rules, checks and model calibration. The [input manifest](outputs/inputs.tsv) identifies the two designs, source files, previous comparison tables and exact method revision.
