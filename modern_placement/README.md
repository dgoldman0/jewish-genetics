# Modern placement against historical Jewish communities

[Start from one modern person](08_single_seed/README.md) · [Add people to a running search](07_incremental/README.md) · [Replay three rounds of discovery](06_replay/README.md) · [Start from a dated burial](05_discovery/README.md) · [Search backward from modern pairs](04_backward/README.md) · [Test the value of a second relative](03_blind/README.md) · [Follow shared intervals in both directions](02_snowball/README.md) · [Read the medieval pilot](01_medieval/README.md) · [Open the pilot explorer](01_medieval/figures/explorer.html)

The model can start from an eligible dated burial or from one of 1,916 public modern participants. For a modern search it finds possible partners, identifies stretches they may share and looks for those patterns in historical DNA. Each historical starting person sets the latest mean date for a new genome-wide search. Repeated matches can point to a particular sampled community. The genetic comparisons leave individual lines of descent unresolved.

## What a family search adds

The [family evidence update](13_family_evidence/README.md) makes 72 pairs among the 28 medieval starting people available to a family search. The measured segments cover 69 of those pairs. The additional comparisons connect the daughter buried in Erfurt grave 51 to her mother and brother, and bring the earlier read evidence for ROQ7 at Tàrrega and I14736 at Erfurt into view. That cross-site comparison passed one of the two placement checks. All 110 main modern extensions remain unchanged.

Across the wider panel, the family search can use 118 pairs, including families in the comparison populations. The [review of 31 eastern nominations](13_family_evidence/outputs/reviews.tsv) keeps the two overlapping Qornet ed-Deir and Erfurt proposals open. They share one chromosome 3 test and supply no accepted route between the two sites. In the [comparison between the two groups](13_family_evidence/search/README.md), the same Erfurt woman ranked highest against both Qornet ed-Deir relatives across all markers. Neither score met the genome-wide threshold.

The [Erfurt transmission study](15_erfurt_transmissions/README.md) uses two documented parent–child pairs to infer what the other parent transmitted across 22 autosomes. At the boy's 16.28 cM chromosome 11 match with the woman in grave 21, all 57 informative high-confidence imputed positions favor the copy from his father. The woman's direct observations agree less decisively, and the full length of continuous sharing remains uncertain. This gives an existing match a possible parental origin. The inferred contributions remain attached to the children and supply no additional measured route.

## What the placement counts mean

The [calibration study](11_calibration/README.md) found a substantial excess of repeated historical matches even below 12 centimorgans. For medieval stretches from 8 to under 12 centimorgans, the pair-weighted rate of passing both marker checks was 42.7%, compared with 6.1% using other people from the same site, population stratum and assay. The cross-era sample had only ten intervals with measurable substitutes.

Modern placement separates into two distinct regimes tested in [Study 11](11_calibration/README.md) and [Study 14](14_dual_carrier_placement/README.md):

- **Single-hop placement** starts from a 12-centimorgan window shared by a modern pair that matches one medieval burial directly, then steps once along a measured medieval segment overlapping that window by at least 4 centimorgans to a second historical person, with no requirement that the modern pair match the second burial directly. Under monotone burial-mean ordering, the main network reached 122 modern participants against a matched-reassignment mean of 110.3 (`p = 0.2254`). Allowing undirected calendar-compatible traversal raises observed reach to 192 against 161.6 (`p = 0.0445`) on the full panel, falling to 129 against 124.3 (`p = 0.3319`) when Erfurt hub `I14903.AG` is held out. A single-hop interval identifies a candidate locus for inspection and leaves carrier specificity open.
- **Dual-carrier same-locus concordance** requires the same modern seed to match *both* medieval burials directly on an interval overlapping their measured medieval segment by at least 4 centimorgans. Across the primary panel, this stricter requirement yields **16 modern–medieval quartets across 9 distinct genomic loci on 8 chromosomes and 23 living Bray participants**, compared with `1.96` quartets, `1.20` loci, and `3.07` participants under matched reassignment (`p = 0.0002` across all three metrics). The enrichment persists after removing singleton reassignment blocks (`8` loci against `0.87`, `p = 0.0003`) and after holding out `I14903.AG` (`3` loci against `0.62`, `p = 0.0097`; `2` against `0.29`, `p = 0.0307` on movable blocks). High-confidence `GLIMPSE2` diploid genotypes (`GP >= 0.99`) favor one transmitted chromosome copy over opposite-copy inheritance in the middle burial on all 16 quartets (`9 of 9` loci) across all markers and on `8 of 9` loci on transversions alone, including zero 4-way opposite homozygotes across `5 of 9` loci (notably the cross-site `ROQ7 × I14852` chromosome 1 segment, where `B0124` and `B0417` are the sole `2 of 467` Bray participants with zero conflicts) and unbroken `6.79–11.47 cM` cores ending in edge breakpoints on the remaining quartets. Across ~20–24 generations in a bottlenecked community, these loci support survival of shared medieval family haplotypes into living Ashkenazi participants, leaving direct lineal descent from a specific buried individual unresolved.

## Expanding the network

The [updated public network](10_network_update/README.md) includes 139 historical segments across 70 pairs. The 17 additional segments at the 12-centimorgan threshold all come from a single comparison pair on Hvar, outside the group reachable from the medieval starting people. Repeating the search for all 1,916 modern participants leaves 122 whose intervals continue through a measured historical link.

The [exploratory search](10_network_update/network/comparison.tsv) allowed segments from 6 to under 12 centimorgans that passed the same other checks. From the 28 medieval origins it reached four earlier people. Two modern pairs continued through one of them, a comparison individual buried in Rome. The other three earlier people include the individual from Blatné in present-day Slovakia. The 8.92-centimorgan match with the daughter at Erfurt was the only one of six new cross-era candidates to pass on both marker sets. The modern starts at Erfurt missed this stretch. The primary study found two close matches by [looking for this particular pattern in a separate modern sample](10_network_update/README.md#what-happened-on-chromosome-9).

The independent Genetic Network Discovery repository uses these public screens for both network expansion and placement along a particular chromosome interval. Its [automatic measurement test](11_calibration/README.md#how-much-of-the-search-ran-automatically) selected historical pairs and recomputed marker counts in batches. The test used archived imputed coordinates. The [first six live requests](09_network_discovery/README.md) concern other pairs and still await measurements.

## When another comparison is worth making

The [review of overlooked pairs](12_reconsideration/README.md) found a route back to one of the 26 supported pairs that the search from Tàrrega missed. Two people buried at Erfurt acquired a mutual contact in round 21. The complete archive records an 18.58-centimorgan match between them on a different chromosome from either of the two matches that suggested the comparison. The later quality filters retain the 18.58-centimorgan match and remove both clues.

When we hid each supported pair in turn, seven of the ten cross-site pairs had no mutual contact in the original network. With six checks per trial, alternating direct and network suggestions recovered 19 of 69 hidden pairs against 13 by direct screening alone. Under the later filters the figures were 10 of 56 against 11. Direct screening remains important for finding a first connection between communities. The review can identify comparisons to reconsider when new evidence arrives.

## Following one modern person backward

The [single-person search](08_single_seed/README.md) reached the medieval network from 619 starting people. For 278, at least one earlier candidate appeared only through a member of the Erfurt or Tàrrega network. The number of available modern partners strongly influenced these results. Of the [287 original nominations](08_single_seed/outputs/review.tsv), [nine now have complete surveys](10_network_update/network/retired.tsv), including both leads from the worked example in the discovery tool. None of the nine nominated windows overlapped a measured segment of at least six centimorgans.

One of [seven candidate windows](08_single_seed/outputs/continuity.tsv) overlaps 8.65 centimorgans of a chromosome 1 segment shared by the original Tàrrega–Erfurt pair. Starting from either of two modern participants recovered that window. Across the wider search, 593 modern people could reach a second checked medieval connection. None of those longer paths retained four centimorgans of the original window throughout. A medieval relative can lead us to another person through a different part of the genome.

## Adding people as evidence becomes available

The [incremental search](07_incremental/README.md) can add a person from the registered public data and reuse earlier comparisons. Two Erfurt burials outside the original search gave the same 52 comparisons whether we added them later or included them from the start. Four people appeared on both shortlists. For each, the two searches favored different chromosomes. Those recurrences suggest where to check for connections. The [12 requests](07_incremental/outputs/queue.tsv) remain open.

The model stores every window score and rebuilds the history of each search from the available checks. With the archived checks, 79 of 150 requests came through another person. With the same measured DNA and all checks withheld, every request came from the starting person.

## What a checked match adds

In the [sixth study](06_replay/README.md), we replayed discovery from 25 medieval starting people with six pair checks each. Following checked matches let us reach an average of 3.36 people per start, up from 2.60 when we kept searching from the same person. Weighting the stretch shared with a partner gave no further gain. With a single budget of 36 checks from six Tàrrega burials, expansion recovered 12 distinct supported pairs compared with five for the fixed search. The seven extra pairs were all within Erfurt. When almost everyone could start a search, ranking the direct scores together found the most distinct pairs.

Of 47 arrivals through an intermediary, 22 had a supported direct match between the original and final people. Just [one path](06_replay/figures/trio.svg) had an interval in common across all three pairs. ROQ4 at Tàrrega and I13862 and I14738 at Erfurt share an overlap of 16.4 centimorgans on chromosome 10. Whether they shared one chromosome copy remains open. This distinction matters for tracing a modern match. A new partner can reveal more of the surrounding community even when the original connection ends with that partner.

The [cross-era forecast test](06_replay/forecast_evaluation/README.md) asked whether giving extra weight to a checked medieval match on the same stretch improved predictions for older people. Among 16 older genomes with enough data, both forecasts chose the same single pair with raw support at eight centimorgans in 48 top choices. Neither located the observed segment. The primary study's density and location checks retained no segment that long. At six centimorgans, five pairs passed those checks and raw verification. Neither shortlist contained any of them. The result supports keeping network expansion and prediction of a particular interval separate.

## Searching from dated burials

The [fifth study](05_discovery/README.md) started from the 28 historical people on the paths involving Erfurt or Tàrrega. Screening 87,182 pairs with enough observed DNA yielded 104 candidate pairs. Three crossed between sites. All 104 pairs had overlapping date ranges. The search expanded the evidence around the starting people, especially in Avar-period Austria and Hungary. None of the original 17 pairs qualified as genome-wide kinship candidates.

The [prediction test](05_discovery/comparison/outputs/decisions.tsv) explains how far that expansion can take us. For each of six starting people, the partners found on other chromosomes predicted the starting person’s withheld DNA better than peers from the same site. Mismatch fell by 1.95 percentage points. Where the starting person's DNA was missing, using those partners to predict the original medieval match increased mismatch by 2.09 points. We keep a partner's own genetic evidence separate from any proposed connection to the medieval community.

## How the starting people entered the search

The [fourth study](04_backward/README.md) selected 5,120 stretches from modern pairs without using historical matches to choose the coordinates. In an exploratory comparison, modern Ashkenazi pairs led to 33 matches among 12 Erfurt burials and five among 12 other German burials of similar coverage and assay in the same date band. The result was sensitive to the small sample.

Following the matches further back gave us a way to test what another historical genome contributes. Among earlier candidates in the wider sample, 5.30% passed two additional DNA checks using the matched intermediate burial, compared with 2.47% on average after exchanging people within sites. The [17 candidate paths involving Erfurt or Tàrrega](04_backward/outputs/focal_paths.tsv) give specific intervals to investigate. The smaller comparison involving the medieval Jewish cemeteries remained inconclusive.

## Earlier placement tests

**The network helps most when we stay on the stretch of DNA that two medieval relatives shared.** In the pilot, giving extra weight to medieval people who shared DNA with a match slightly reduced accuracy on other chromosomes. The explorer therefore shows observed candidates and comparison rates. It gives no inferred rank to a medieval person on the strength of a network connection.

The [second study](02_snowball/README.md) asks how much we can learn by staying on the same stretch of DNA. Two medieval people at Erfurt led to a Turkish Sephardic participant as well as the eastern Ashkenazi participant whose earlier match defined the interval. Working backward from two modern pairs highlighted two Erfurt burials. On the same intervals, the search predicted agreement at reserved markers more often than shuffling people within comparison groups did.

Across 163 starting intervals the first search produced 36 matches outside the starting register. One further candidate emerged on the second search. At additional positions less sensitive to DNA damage, that person matched a Tàrrega man more closely than 23 of 47 peers from the same Belgian cemetery. The [candidate records](02_snowball/outputs/additions.tsv) preserve the interval, its original partners and the checks needed to assess a proposed link. The later burials remain leads for further comparison. The [maternal comparison](02_snowball/outputs/maternal.tsv) with documented communities in Mallorca and Portugal follows a separate line of evidence.

The [third study](03_blind/README.md) started from 54 additional medieval segments in 39 regions. We withheld population labels for the 1,449 people outside the original Behar sample of 325. Using both medieval relatives to select modern matches improved the reduction in expected conflicts at reserved markers from 13.47% to 16.18% compared with using one relative at a time. The target was the shared pattern inferred from the two medieval genomes. The extra gain from a second relative remained uncertain when we tested directly observed medieval alleles.

Only three people in the wider Behar sample matched a full segment, close to the shuffled expectation of 1.8. In a separate exploratory comparison of 467 Ashkenazi participants in the Bray study, four repeated short windows passed a further check for agreement among modern participants. Two came from the original Tàrrega–Erfurt pair on chromosomes 3 and 16. Different people matched each window. The data leave open whether they inherited a common chromosome copy.

To explore the [original pilot](01_medieval/DESIGN.md), open the pilot HTML file locally in a browser. Select a modern panel and then a numbered public profile. The bars compare reported segment lengths per possible pair. The table beneath them lists overlaps involving two related medieval people. The chromosome 12 example shows the coordinates behind one such entry. All data are embedded, and the viewer works offline.

## How this model can grow

The [acceleration pilot](../acceleration/01_pilot/README.md) reproduced all 33 tables of the medieval replay with the Radeon GPU counting observed mismatches and the CPU calculating the weighted expectation. A separate test found that the way GLIMPSE2 groups input files can change genotype probabilities. Future comparisons should record the file list, its order and threads per region alongside the resulting calls.

The [reconstruction experiment](../acceleration/02_glimpse/README.md) kept the same four technical inputs in the same order. A mixed CPU and GPU calculation reproduced the intermediate probabilities and final records. This gives us a way to test a faster computation against a fixed batch before using it in a search. Comparing results across different batches still requires a separate check.

The [rephasing experiment](../acceleration/03_rephasing/README.md) preserved the installed program’s calls and genotype probabilities in two regions from one public sample. A revised CPU routine reduced rephasing time by 5.8% alongside mixed imputation. The scheduler can assign whole regions without regrouping the samples. Its effect on a live search remains unmeasured.

The [incremental search experiment](../acceleration/04_reuse/README.md) retained every window score so that a new connection could change which interval the search pursued. With the background and marker split fixed, adding 78 comparisons to 1,989 cached requests took 6.67 seconds against 114.28 seconds from scratch. The initial cache took 102.94 seconds to build. Both complete searches reproduced all 33 archived tables. A change to the underlying panel requires fresh calibration under this design.

Each numbered study records its own evidence, prediction target, comparison models and checks. The [first prediction rule](model.py) takes training counts, modern panel labels, historical group labels and a symmetric matrix of measured genetic sharing. The [medieval data adapter](01_medieval/sources.py) handles the original file formats and the choice of one record per person.

| Evidence available from a primary study | How it enters a later comparison |
| --- | --- |
| A dated burial with a checked genetic record | Retain the date range, site, assay, quality record and alternative technical records under one person. |
| Pairwise sharing by chromosome | Use measured intervals to rebuild connections on training chromosomes. Keep evidence from different methods identifiable. |
| A complete search against a public modern panel | Record every searched pair, including zero detections, the detection threshold, the marker set and all reported coordinates. |
| A candidate overlap with two members of a family | Check the common physical and genetic span and the observed alleles. Preserve the possibility of a single shared copy. |
| A historical connection or population affinity alone | Keep it as context until a test establishes what it predicts. |

The first release covers seven people from Tàrrega and 24 from Erfurt. Norwich and older communities lack the same modern comparison in this release. A missing search must stay distinct from a search that found zero segments. A new numbered study can compare an updated model with this one on the same people and chromosomes, then evaluate performance separately on new data. Keep the original rule available for replay and register changes before scoring.

The [comparison of two relatives with each partner alone](03_blind/outputs/gain.tsv) uses identical coordinates and eligible modern participants. A prospective test could use directly observed DNA from a newly studied relative to check alleles predicted before that person entered the model. The third and fourth studies held out the Tàrrega burial recorded as ROQ12. The [primary study's low-coverage check](../medieval_jewish_kinship/README.md) found inflated sharing after imputation in that sample. A prospective test requires evidence that the relative shared the interval and enough direct measurements to evaluate it.
