# A chromosome 18 resemblance between Trogir and Ottoman Marmara

**The Dobrić lead survived a test using the original DNA reads.** On the stronger half of the proposed match, the person buried at Dobrić in present-day Croatia resembles both the woman from Zeytinliada and the infant from İznik in present-day Türkiye. The resemblance also appears at tens of thousands of bases outside both marker sets used in the earlier comparison. The evidence supports investigating a short stretch inherited in common. It leaves the length of any shared copy uncertain.

Grave 8 at the Dobrić necropolis in Trogir contained a **female fetus estimated at 34–40 weeks of gestation**. The excavators assigned the grave to 300–600 CE by archaeological context. The study identifies the petrous bone sample as I26709 ([Olalde and colleagues, Data S2](https://doi.org/10.1016/j.cell.2023.10.018), table 1, row 85). Her DNA gives us evidence about a family living many centuries before either Marmara burial. Any shared ancestry would run through earlier relatives.

The woman from Zeytinliada, I14820, dates to 1479–1635 calibrated CE and the male infant from İznik, I14844, to 1490–1639 calibrated CE. Even the closest ends of the [burial dates](outputs/people.tsv) put 879 years between Dobrić and the earlier Marmara range. The result cannot place a common ancestor in a particular community or establish a route between the Adriatic and the Sea of Marmara.

## Testing the part that stood out

The [network search](../11_marmara_network/README.md) found that the two reconstructed chromosome copies at Dobrić could accommodate all 90 strongly predicted alleles available for comparison. The better individual copy disagreed at four positions. Most of the favorable score came from the second half of the 3 centimorgan (cM) interval. We [selected those 1.5 cM](DESIGN.md) for a direct test before scoring the Dobrić reads.

At 334 common variants between 52.75 and 54.25 cM, we could compare the Dobrić reads with the two Marmara libraries. The [direct score](outputs/direct.tsv) was +30.70, with positive contributions from transversions and from 59 sites outside both marker panels. The score remained positive at +28.33 under stricter read filters. At all four [earlier disagreements](outputs/phase_check.tsv), the Dobrić reads contain the predicted allele. The reads leave open which chromosome carried it.

We simulated unrelated people by drawing pairs of chromosomes from a European reference panel and giving each simulated person the same number of reads as Dobrić at every tested site. In [4,096 comparisons](outputs/calibration.tsv), **12 simulated people** equalled or exceeded the observed score with the actual Marmara predictions. When we also simulated the two sources with a shared chromosome, eight did so. The earlier search had already singled out this burial and this half of the interval. These counts describe a targeted comparison. They give no probability of kinship and omit the many opportunities for a chance lead in the original search.

## What the DNA between markers adds

We next removed the historical markers and all sites on the saved imputation grid. For each pair we measured how often reads differed between people, allowing for how often two reads from the same person differed. We compared this excess with the rest of chromosome 18 at similar read depths and distances from the excluded markers. Lower values indicate closer agreement.

| Comparison in the selected 1.5 cM | Bases compared | Excess differences per million bases | Expected per million | Other windows at least as close |
|---|---:|---:|---:|---:|
| Dobrić and Zeytinliada | 31,239 | 53 | 343 | 0 of 55 |
| Dobrić and İznik | 30,490 | 73 | 325 | 1 of 55 |
| Zeytinliada and İznik | 29,276 | 174 | 349 | 10 of 55 |

Both Dobrić comparisons [remained closer than expected](outputs/pairs.tsv) under stricter trimming and quality filters and when we counted only transversions. The stricter filters weakened their ranks to nine and four other windows at least as close, respectively. Restricting the analysis to fragments that missed every original panel marker gave two and four. The observations come from the same three libraries, and the pairwise comparisons reuse people.

## How much could they have shared?

Across the stronger half we obtained confident genotypes for all three people at [5,405 positions](outputs/calls.tsv). At 143 of them the reads contained two different bases. The genotype calls retained variation at 54 positions. At every one of those 54 positions, all three could carry an allele in common. Determining whether those alleles traveled together on a single chromosome is harder.

The direct common-variant score was concentrated in the last 0.75 cM. The preceding quarter scored −9.29 and the final quarter +39.99. One reconstructed Dobrić copy matched all 42 strong predictions in that last quarter, as did [five of 1,006 phased European reference chromosomes](outputs/reference.tsv). Across the entire 3 cM, the better Dobrić copy disagreed four times in 90 comparisons. The closest reference copy disagreed six times. The same reference panel helped reconstruct the ancient genotypes, and these counts are descriptive. The [comparisons between markers](outputs/quarters.tsv) extend beyond the final quarter, so we cannot infer a breakpoint from that change in score.

Across the first half the direct score was −2.54. At [one position](outputs/conflicts.tsv) on chromosome 18, base 30,356,647 of GRCh37, every usable Dobrić and Zeytinliada read carried T, and every İznik read carried C. The 14 Dobrić reads came from [13 distinct fragment endpoints](outputs/molecules.tsv), with both orientations present. The stricter analysis retained 12 T, six T and eight C reads, respectively. This site lies on the imputation grid, which explains its absence from the comparison between markers. The combined 3 cM score passed the aggregate tests, yet this conflict weighs against an uninterrupted three-person copy across the full interval.

**The new evidence strengthens the Dobrić–Marmara comparison.** The earlier Erfurt leads concern a separate question. None of the [accepted Jewish network segments](../11_marmara_network/outputs/layers.tsv) crosses this interval. The earlier [Dobrić–Erfurt candidates on chromosome 1](../../historical_network/10_network_update/outputs/tracts.tsv) fell in a region excluded from the network. This result adds no network link and supplies no defensible pedigree degree or religious identification.

The [reproduction guide](REPRODUCTION.md) describes the controls, additional checks and limits of the comparison.
