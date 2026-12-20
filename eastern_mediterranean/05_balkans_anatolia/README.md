# Balkan and Anatolian candidates in the medieval cemetery search

**Thirteen of 390 Balkan–Anatolian pairs gave a candidate stretch. None of those stretches coincided with the DNA that first drew attention to either person at Erfurt or Tàrrega.** The count of 13 also falls within the range observed when similarly covered people take the candidates' places. The evidence leaves the Jewish network unchanged.

The [previous search](../04_erfurt_connections/README.md) found 54 western–eastern comparisons in which two choices of reference population preserved at least eight centimorgans (cM) of the same stretch. Several involved the same person. The 43 Balkan leads came from 39 people and the 11 Anatolian leads from 10. All 390 combinations had received a genome-wide screen. Earlier work had also tested 24 directly in the later period and used three as background comparisons, one of them among those 24. The [new comparison](DESIGN.md) tested every pair directly and searched for individual stretches across all 22 autosomes.

## Do the original connections continue?

Five people at Erfurt had leads in both regions. Each of the [nine combinations](outputs/shared.tsv) involved two different chromosomes. Even if both connections were real, the person at Erfurt could have inherited the stretches through separate branches of their family. The direct comparisons between the Balkan and Anatolian people in those nine combinations yielded no stretch anywhere in any of the four short searches.

The two closest positional coincidences involved **different** people at Erfurt. Two burials in Serbia had suggestions on chromosome 10 overlapping the proposed Çapalıbağ–Erfurt stretch. We compared each person directly to the person at Çapalıbağ, I20571. Both [intersections](outputs/windows.tsv) had observations in every half-centimorgan bin with the mixed reference. Across 273 positions for Timacum Minus and 265 for Viminacium, the log likelihood ratios for one shared copy versus background were −6.25 and −6.07. Background fit both intervals better in every analysis. The earlier [permissive read result](../04_erfurt_connections/outputs/anatolia_scans.tsv) began at 138 cM, beyond the two intersections ending at 127.5 and 130 cM.

Across all pairs, [859 comparisons with western positions](outputs/western.tsv) yielded zero overlap, even counting partial intersections and calls confined to a single analysis. An additional check included all 74 initial western stretches involving the same 49 people, including those lost after changing references. The result stayed the same.

## What the eastern comparisons uncovered

The [13 primary pairs](outputs/intervals.tsv) gave 14 stretches. Four pairs retained at least 8 cM with one or both regional reference groups. Three retained that much with both. The table gives the length common to the mixed, Balkan and Anatolian reconstructions.

| Burial sites and public identifiers | Date ranges in CE | Chromosome | Common interval in cM | Length in cM |
|---|---|---:|---:|---:|
| Ploieşti-Triaj I10495 and Çapalıbağ I20571 | 991–1025 and 1444–1618 | 2 | 48.5–69.5 | 21 |
| Samovodene I2525 and Cedit I4529 | 889–989 and 203–319 | 3 | 172.5–183 | 10.5 |
| Hvar-Radošević I33811 and İznik-Yenişehirkapı I14839 | 300–500 and 426–541 | 14 | 71.5–82 | 10.5 |

The [published dates](outputs/people.tsv) place the people with the longest of these three stretches centuries apart. The person at Çapalıbağ is the same one who appeared in the Erfurt comparison on chromosome 10. The new agreement lies on chromosome 2, and the earlier Erfurt leads for the person at Ploieşti-Triaj lie on chromosomes 1 and 18.

The Hvar and İznik dates overlap in late antiquity. The Hvar range comes from archaeological context. To check for effects of ancient DNA damage we repeated the search using transversions, a subset of markers less susceptible to common damage changes. At the chromosome 14 position the 118 transversions favored background.

At Samovodene and Cedit the [transversion scores](outputs/focus.tsv) favored sharing in both halves of the chromosome 3 interval. Two assays of Cedit library S4529.E1.L1 allowed a closer check. Replacing shotgun calls with capture calls changed the number of informative positions from 199 to 184, with all bins occupied. The [all-marker score](outputs/cedit_windows.tsv) fell from +12.62 to −0.59. The transversion score remained positive at +2.93, below the level needed to call a stretch. None of the four primary Cedit matches reappeared with capture. The result depends on how we sampled the alleles.

In total, 29 pairs had a stretch in at least one of the four searches. The sole transversion-only call, Emona–Çapalıbağ on chromosome 2, occurred in a different pair from all 13 primary calls. The [direct regional test](outputs/direct/pairs.tsv) found no qualifying interval across the 390 pairs. All five [positive controls](outputs/controls.tsv) recovered a common 12 cM in 20 of 20 priority draws. The short search recovered all five with the mixed reference and four with all checks. It missed the Tàrrega–Erfurt control on transversions. A missing transversion call alone gives limited evidence against a relationship.

## Two relatives at Hvar

A separate observation made the chromosome 18 results worth examining. The child in grave 19 and the adult in grave 12, burial A7, were [reported as second-degree relatives](https://pmc.ncbi.nlm.nih.gov/articles/PMC11600397/). Each had a primary stretch with a different Anatolian person. The two stretches coincided over 24.5 cM, including 17.78 cM within a stretch the earlier regional analysis recovered between the relatives themselves.

The [six comparisons](outputs/focus.tsv) separate the family relationship from the two suggestions. The Hvar pair shared a long stretch there with all three reference groups. The two cross-regional calls appeared only with the mixed reference. Exchanging their Anatolian partners lost both calls. The two Anatolian people also showed no stretch together there. These observations offer little support for a single inherited copy connecting all four. The Hvar person in the chromosome 14 comparison above came from a different grave.

## How unusual were 13 pairs?

[Matching](CONTEXT.md) replaced each person with someone from the same region, tested by the same assay, with similar marker coverage. Replacing just the Balkan people yielded eight primary pairs. Replacing just the Anatolian people also yielded eight. Replacing both yielded eleven. Across 8,192 exchanges that kept each person's comparisons together, the [central 95% of counts](outputs/context.tsv) ran from 4 to 16. The median was 10 and 1,666 exchanges reached at least 13. The comparison groups may contain real relationships. They give a sense of the background frequency of calls with these data, without estimating the false-positive rate.

[Removing two people with conflicting source records](QUALITY.md) changed two of the 13 primary pairs and preserved the same three stretches across the regional references. The combination of ordinary counts, sensitivity to the observed alleles and lack of overlap leaves the eastern suggestions as individual leads. For the network, the most informative future observation would be a third person sharing the same stretch with both ends of a western comparison, supported by independent observations of the bases there.

The [reproduction guide](REPRODUCTION.md) describes the public inputs, record discrepancies, checks and timing.
