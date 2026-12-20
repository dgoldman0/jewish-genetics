# Ottoman Palestine and the eastern Mediterranean

**The search recognized a family at Tell el-Hesi and six pairs of relatives in Anatolia.** The archive already records all seven relationships. Across 2,138 comparisons between eastern burials and people buried in medieval Jewish cemeteries in Europe, none reached the threshold for a segment search. The result shows how much depends on who has been sampled. For Ottoman Palestine the entire historical comparison rests on two sisters from one grave.

## A family northeast of Gaza

At Tell el-Hesi, about 26 kilometres northeast of Gaza, two infants were buried together. [Ullinger and colleagues](https://doi.org/10.1086/720748) identified them as sisters and interpreted the evidence as indicating fraternal twins. The [excavation account](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Ullinger%20et%20al%202022%20A%20Bioarchaeologial%20Investigation%20of%20Fraternal%20Stillborn%20Twins%20from%20Tell%20el%20Hesi.pdf) describes a Bedouin burial ground and explains how a small, selected portion of the excavated remains came to be available for study.

The paper dates the Ottoman cemetery to **1600–1800 CE**. The [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW), release v66.p1, assigns **1400–1700 CE** to the burial by archaeological context. Both ranges remain in the record. Neither gives a precise year for the sisters. The public sequences belong to [project PRJEB53219](https://www.ebi.ac.uk/ena/browser/view/PRJEB53219). The cemetery context establishes a place to test the method. Evidence for Jewish families living in Ottoman Palestine would require separate historical support.

The sisters have very different amounts of surviving genetic information. The archive reports 379,613 covered positions on its standard capture panel for I11094 and 703,151 for I11095. After matching positions and applying the pilot filters, 183,933 markers were available in both, including 28,780 transversions. The screen recovered the same stretch of at least 12 centimorgans (cM) in **all 20 marker selections**. Each selection also had to support the interval using transversions, a subset of changes less susceptible to common ancient DNA damage.

This gives us a useful test of sparse observations. One sister falls below the 600,000-position threshold used for many capture-based imputation screens. Their relationship is also unusually close. Recovering it leaves open how often the method could detect a distant cousin.

## What extended across sites?

We used the [registered historical test](DESIGN.md) and the public marker stability procedure from the Ancient DNA Cross-Site Kinship project. It estimates background similarity on separate sets of chromosomes, adjusts those expectations by genomic region and screens every available pair. For pairs that pass, the method searches for overlapping segments using both the full marker set and transversions. At least 11 of 20 alternative marker selections must cover the same complete 12 cM interval. Each selection reuses the underlying observations.

The eastern part of the [register](outputs/people.tsv) includes 41 people from present-day Turkey, nine from Sidon in Lebanon, two from Tell el-Hesi, one from Tell Masaikh in Syria and one from Chios in Greece. We used archive mean dates from 1000 through 1850 CE to locate comparisons around the Ottoman period. The source date ranges take precedence for interpretation. The [Sidon mass burials](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/) include people of varied origins. A burial place alone gives no assurance that a person's family had lived there for generations.

The comparison group includes 32 people buried at Erfurt, seven at Tàrrega and two at Norwich after the earlier placement study's eligibility and quality checks. Four earlier [Norwich suggestions involving Tell el-Hesi](outputs/prior_norwich.tsv) all involved two records that failed the [base-composition audit](../../medieval_jewish_kinship/README.md). Those comparisons remain unresolved. Treating them as failures in this new screen would overstate its coverage.

| Historical comparison | Possible pairs | Scored | Stable |
|---|---:|---:|---:|
| Within an eastern site | 167 | 156 | 7 |
| Between eastern sites | 1,264 | 1,222 | 0 |
| Eastern sites and Erfurt | 1,728 | 1,661 | 0 |
| Eastern sites and Tàrrega | 378 | 371 | 0 |
| Eastern sites and Norwich | 108 | 106 | 0 |
| Within a medieval Jewish cemetery | 507 | 470 | 4 |
| Between medieval Jewish cemeteries | 313 | 293 | 1 |

The [full screen](outputs/screen.tsv) scored 4,279 of 4,465 pairs. Too little shared coverage prevented 95 comparisons. Damage restrictions accounted for 91 more. The method selected 13 pairs, of which 12 qualified as stable. One comparison within Norwich requires an identity check. Of the 82 possible comparisons between the sisters and the medieval Jewish samples, 80 could be scored.

The [family records](outputs/families.tsv) show how the eastern results fit together. At Çapalıbağ in western Anatolia, one person connects to two others in graves spanning the early Ottoman centuries. The two pairs retained their respective intervals in 19 and 20 selections. The other four Anatolian pairs come from earlier contexts. All six are recorded in the archive of the [Southern Arc study](https://doi.org/10.1126/science.abm4247).

The method also recovered both Erfurt parent–child controls and the known relationship between ROQ7 at Tàrrega and I14852 at Erfurt in all 20 selections. The latter is the only stable comparison across sites in this panel. These controls show that the method can recognize a relationship across two cemeteries. One successful cross-site example gives little information about sensitivity across several centuries.

## Following the modern leads

The [earlier backward search](../../modern_placement/04_backward/README.md) had returned the same modern pair for both sisters. One modern participant belongs to the Ethiopian Jewish sample. The other lacks a population label. The pair contributed 27 of 5,120 selected intervals. Only six of 3,578 modern pairs contributed more. That gave this pair many opportunities to recur.

We recalculated all 27 intervals against 5,137 historical records and recovered the same 17 [initial matches](outputs/matches.tsv). The first sister matched on chromosome 14 and the second on chromosome 22. Both windows had enough markers for the [reciprocal check](outputs/sisters.tsv). Neither sister passed at the other sister's location. Two other historical people also passed at the chromosome 14 location. The chromosome 22 result was unique among 3,899 testable historical records. That finding concerns one interval selected from a much wider search. The two results give us no common stretch connecting all four people.

### The eastern Jewish comparison

The earlier search had set aside people already examined in the Mediterranean population studies. We therefore [registered a separate search](DIASPORA.md) including 78 people from the eastern Jewish panels, 70 from other Jewish panels and 157 regional comparisons. The 78 include the Turkish and Bulgarian Jewish samples and the Middle Eastern, Caucasus, Syrian and Central Asian Jewish samples. Two people represent the Syrian Jewish samples. The comparison populations include Bedouin, Palestinian, Lebanese, Syrian and Druze participants.

We [fixed 8,158 modern starting intervals](outputs/diaspora/lock.tsv) before testing the historical calls. The 3,002 eligible pairs within the eastern Jewish set supplied **370 intervals**. The historical test used 94 people after removing the damage-restricted record. We tested the two halves of each interval separately, including the direction of evidence at transversions. We then divided the markers into two sets and required both sets to pass at the same location. The division measures sensitivity to marker choice. It reuses the modern discovery and the historical individuals.

| Historical recipients for the 370 intervals | Testable comparisons | Initial matches | Initial matches with enough markers for both sets | Passed both |
|---|---:|---:|---:|---:|
| Tell el-Hesi sisters | 657 | 0 | 0 | 0 |
| Other eastern burials | 17,338 | 18 | 12 | 0 |
| Medieval Jewish burials | 10,788 | 4 | 4 | 0 |

The [18 eastern leads](outputs/modern_review.tsv) involved 14 people. Ten matches occurred in Turkey, six at Sidon and two at Tell Masaikh. Six lacked enough markers for the stricter comparison. The remaining twelve failed to repeat across both sets. The four initial matches in medieval Jewish burials were all at Erfurt.

The search gave some communities far more opportunities than others. Only 14 of the 370 starting intervals involved a member of the Turkish Jewish sample, including eleven paired with a Bulgarian Jewish participant. Just one included a member of the Syrian Jewish sample. Even with all 370 starts, we have little evidence about the historical connections of those two communities specifically.

The [regional comparisons](outputs/diaspora/summary.tsv) produced eleven initial matches to the sisters across 13,600 testable comparisons. Four had enough markers for both sets. None repeated. Regional pairs supplied 7,516 starts, over twenty times as many as pairs within the eastern Jewish set. Raw counts cannot establish which modern populations have closer ties to the family.

**Dividing the markers cost substantial sensitivity.** In a positive control we replaced a random half of the observed historical calls with the allele proposed by each modern pair. For the eastern Jewish starts against eastern burials, the first screen recovered 13,225 of 17,995 eligible simulated examples (73.5%). Only 11,396 examples had enough observations for the split test. Of these, 2,953 passed both sets (25.9%). This idealized exercise measures the effect of thinning the available evidence. It gives no estimate of family degree or the probability that an individual lead is genuine.

## Implications for the network

The historical method can recover a family in Ottoman Palestine with uneven genetic coverage. The present sample leaves the history of Jewish communities there largely untested. With only one documented family, an additional match to either sister could reflect that family's particular history. More independent, well-dated burials in the southern Levant would make it possible to ask which patterns recur across families. An independently documented Jewish burial sample would address a different and more direct question about connections to the diaspora.

The modern search supplies specific locations to revisit if denser data become available. None met the registered replication rule. All historical and modern results remain separate from the active network. The [reproduction notes](REPRODUCE.md) describe the sources, screening procedures and checks.
