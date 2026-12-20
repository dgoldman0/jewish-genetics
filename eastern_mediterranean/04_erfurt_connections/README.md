# Looking east from Erfurt, Tàrrega and Norwich

**Four pairs showed some local resemblance. None supplied enough evidence to extend the Jewish kinship network.** The most informative comparison involves an infant buried at Sipar on the Adriatic and a woman buried centuries later at Erfurt. Their reads agree unusually often in one part of chromosome 3. We could compare them there with two other people, one from Erfurt and one from western Anatolia. That comparison helps explain why a stretch that looks promising in a search can remain difficult to assign to a family.

The [backward search](../../modern_placement/08_single_seed/README.md) had pointed to two Croatian burials through modern participants and people buried at Erfurt. A separate search for individual stretches of shared DNA led to two burials at Çapalıbağ in western Anatolia. For each pair we returned to the original sequencing reads and asked how much of the proposed stretch could plausibly have come from one shared chromosome copy.

## The two Croatian leads

The [published excavation and genetic data](https://pmc.ncbi.nlm.nih.gov/articles/PMC10752003/#supplementary-materials) put the infant in grave 9 at Sipar in 650–800 CE and the woman in grave 23 at Čepinski Martinci in 650–870 CE. Their proposed matches are women from graves 45 and 47 in Erfurt's medieval Jewish cemetery. The [Erfurt study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9793425/) gives neither woman an individual radiocarbon date. Even the latest ends of the Croatian ranges place the burials several centuries apart from the Erfurt community. The question concerns older shared ancestry. A relationship within a few generations would be chronologically implausible.

Three modern starting pairs led to the same Sipar comparison and two to the same Čepinski Martinci comparison. Each set of routes reused a single pair of burials. We held the two proposed intervals fixed at 12 centimorgans (cM), a measure of genetic length. We then looked beyond the marker panel that supplied the original observations. The [read comparison](outputs/read_review.tsv) counts expected differences per million positions where both people had usable reads. The exterior comparison omits the interval and 12 cM on either side.

| Pair | Chromosome and interval | Positions outside the panel in the interval | All differences per million, interval / exterior | Transversions per million, interval / exterior |
|---|---|---:|---:|---:|
| Erfurt I13867 and Sipar I26766 | 3, 105–117 cM | 662,641 | 3,267 / 3,576 | 1,046 / 1,062 |
| Erfurt I14903 and Čepinski Martinci I35081 | 4, 37–49 cM | 254,061 | 2,990 / 3,273 | 984 / 1,083 |

Both pairs differed about 9% less often inside the proposed stretch. Transversions, which are less susceptible to typical ancient DNA damage, distinguished the two results. At Sipar, the difference fell to 1.5% on transversions. Of [17 nonoverlapping windows](outputs/tiles.tsv) of the same length on chromosome 3, the nominated window had the lowest overall difference rate. Five others had lower transversion rates. On chromosome 4, three other windows had a lower overall rate and three had a lower transversion rate. One had both.

### A chance to exchange partners

The second search placed a different Erfurt person, I13866, and a man from Çapalıbağ, I20572, on chromosome 3 at 85.5–117 cM. Their candidate stretch contained the entire Sipar window. We could therefore ask which of the Erfurt people more closely resembled each eastern person at the very same 238,459 positions outside the marker panel.

| Eastern burial | Differences per million with Erfurt I13867 | With Erfurt I13866 | Transversions per million with I13867 | With I13866 |
|---|---:|---:|---:|---:|
| Sipar I26766 | 3,503 | 3,981 | 1,026 | 1,229 |
| Çapalıbağ I20572 | 3,311 | 3,384 | 1,047 | 1,189 |

The Sipar infant was closer to the originally proposed partner on both measures and in both halves of the interval. The man from Çapalıbağ also resembled **that same woman** more closely across the full window. Together the original pairings had fewer differences than the exchanged pairings. The advantage came from Sipar. With just two Erfurt comparisons, an individual difference in diversity or sequencing could contribute to the pattern. The [exchange](outputs/pairing.tsv) gives a reason to retain the Sipar interval for future comparison. The evidence for two separate family connections is weak.

### What the reads could distinguish

An inherited chromosome copy should allow both people to carry the same allele at each position along its length. At five of 245 [confidently called positions](outputs/markers.tsv) on the original grid inside the Sipar window, the two individuals appeared homozygous for opposite alleles. Similar positions elsewhere on that chromosome predicted about seven such conflicts. The Čepinski Martinci comparison had only nine positions with confident calls in both people and no observed conflicts. Very limited depth at Erfurt grave 47 restricts that test.

The [reconstruction from the reads](outputs/scans.tsv) found no qualifying tract at either location under either reference choice. We tested how much of an imposed shared copy the same method would recover using the actual marker spacing and read depths. Among 2,048 [simulations per location](outputs/recovery.tsv) with the Croatian reference, it recovered at least half of the Sipar stretch in 93.9% of trials and at least half of the Čepinski Martinci stretch in 69.2%. Recovery of the entire 12 cM fell to 53.9% and 26.6% respectively.

The weight of evidence across all markers in the window helps interpret those misses. Only three simulated full copies at Sipar and one at Čepinski Martinci gave likelihood scores as low as the observed ones. The observed scores also exceeded most simulations with no imposed sharing. The model assumes independent positions drawn from the same reference population. It omits the original selection for unusually close matches. These comparisons weigh against a continuous copy spanning either window. Shorter sharing, population resemblance and selection among many opportunities remain plausible.

## What the wider search added

The [original regional study](../02_historical_search/README.md) directly tested the later sample. We extended the segment test to every eligible eastern–western pair in its 392-person panel. The western group comprises 32 people from Erfurt, seven from Tàrrega and two from Norwich. The 351 eastern people represent the Balkans, Anatolia and the Levant. The [coverage counts](outputs/coverage.tsv) use archive mean dates of 1–1850 CE. Earlier burials added 10,370 direct comparisons. Of 3,562 comparisons in the previous later fit, 3,560 remained eligible. Two fell below the [marker overlap requirement](outputs/changes.tsv) when the reference panel changed.

| Eastern region | Eligible pairs | Individual stretch ≥8 cM | At least 8 cM repeated with another reference | At least 12 cM repeated |
|---|---:|---:|---:|---:|
| Balkans | 9,302 | 120 | 43 | 33 |
| Anatolia | 3,593 | 39 | 11 | 10 |
| Levant | 1,035 | 9 | 0 | 0 |
| Total | 13,930 | 168 | 54 | 43 |

The regional method recovered all [five control pairs](outputs/controls.tsv), including ROQ7 at Tàrrega and I14852 at Erfurt. No eastern–western pair reached its joint segment criterion. That method requires substantial total sharing before it checks how often a particular 12 cM recurs. An isolated 12 cM stretch alone cannot qualify.

The table therefore also shows a second test that can detect individual stretches using one observed allele per person at each position. It returned [170 candidate stretches](outputs/intervals.tsv) in 168 pairs. Changing the reference left at least 8 cM in common for 54 pairs involving 29 western and 49 eastern people. Five of those comparisons overlap near 63 cM on chromosome 7, with two involving ROQ7 and two involving the same other person at Erfurt. Counting each as independent support would exaggerate the evidence. A scan restricted to transversions recovered no eastern–western stretch at the same location. This version also missed the established Tàrrega–Erfurt relationship, even though the broader regional method recovered it in all 20 marker selections.

Across the [31 prior windows in 30 pairs](outputs/backward.tsv), neither method recovered the nominated location. One pair had a primary stretch elsewhere. The backward search has supplied specific places to investigate. Its candidate counts give little guidance about how many intact segments will survive these checks.

## Two comparisons in western Anatolia

Two of the three longest overlaps retained after changing references involved people buried at Çapalıbağ. All four people in these two comparisons are distinct. The [Southern Arc study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10064553/#supplementary-materials) reports direct dates of 1325–1425 CE for I20572 and 1444–1618 CE for I20571. The first range overlaps the broad dating of Erfurt. The second postdates the 1296–1394 CE radiocarbon range for the woman in Erfurt grave 57, I14737. The [burial register](outputs/burials.tsv) distinguishes individual dates, archaeological context and the archive ranges.

* On chromosome 3, both single-allele reconstructions gave 31.5 cM for I13866 and I20572. Using the read counts weakened the evidence in the second half under both references. Neither reference yielded a tract.
* On chromosome 10, both reconstructions gave 38.5 cM for I14737 and I20571. The read counts retained some support towards the far end. Lowering the penalty for starting a tract produced **11.5 cM at 138–149.5 cM** with the mixed reference alone. At [135,566 unused positions](outputs/fragment.tsv) the two people differed at an estimated 3,222 per million, close to 3,255 in the remainder of the nominated interval. The corresponding transversion rates were 931 and 952 per million. Only three original grid positions in the whole 38.5 cM gave confident genotypes in both people.

The primary [read reconstruction](outputs/anatolia_scans.tsv) recovered neither full stretch nor a shorter one. With the mixed reference, [simulated full copies](outputs/anatolia_recovery.tsv) yielded at least half the nominated length in 99.5% and 99.1% of trials respectively. This weighs against the original long stretches under the tested model. The chromosome 10 fragment deserves a separate check if additional data become available. Its location was chosen after looking at these reads.

## Implications for the network

The search now reaches early burials that the first genome-wide filter passed over. It also gives us a way to examine resemblance at a place on a chromosome, even when a pedigree is centuries beyond reach. The most useful new evidence would be additional, independently sampled people who can be compared at the same positions. The chromosome 3 exchange shows how that comparison can change the interpretation of a proposed connection.

Among the 52 pairs with reference agreement still awaiting read checks, two bring the search back to Sveta Ana in Croatia. ROQ2 at Tàrrega and I35010 at Sveta Ana retained 13.5 cM on chromosome 10. ROQ3 and I35014 retained 19.5 cM on chromosome 18. I35010 is one of the two women for whom the [earlier read analysis](../03_interval_validation/README.md) supported distant kinship. Their [reconstructed shared stretches](../03_interval_validation/outputs/tracts.tsv) include none on chromosome 10. The new comparison involves a familiar person and a separate stretch of DNA. Both Tàrrega proposals failed the transversion-only scan.

No new pair entered the network. The present evidence leaves the community affiliations of the eastern burials and the history of Jewish settlement in Ottoman Palestine open. The earlier gaps in Egyptian nuclear data and in independent families from the southern Levant remain.

[Study design](DESIGN.md) · [Reproduction and audit](REPRODUCTION.md) · [Sources and checksums](outputs/inputs.tsv)
