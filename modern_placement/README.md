# Modern placement against historical Jewish communities

[Test the value of a second relative](03_blind/README.md) · [Follow shared intervals in both directions](02_snowball/README.md) · [Read the medieval pilot](01_medieval/README.md) · [Pilot design](01_medieval/DESIGN.md) · [Open the pilot explorer](01_medieval/figures/explorer.html)

The first model describes where a modern public reference profile has candidate DNA matches among people buried at Tàrrega and Erfurt. It compares each profile with the other members of its panel and locates matches to medieval relatives on the same stretch of a chromosome. The burial records locate those medieval people in time and space. The genetic comparisons leave individual lines of descent unresolved.

**The network helps most when we stay on the stretch of DNA that two medieval relatives shared.** In the pilot, giving extra weight to medieval people who shared DNA with a match slightly reduced accuracy on other chromosomes. The explorer therefore shows observed candidates and comparison rates. It gives no inferred rank to a medieval person on the strength of a network connection.

The [second study](02_snowball/README.md) asks how much we can learn by staying on the same stretch of DNA. Two medieval people at Erfurt led to a Turkish Sephardic participant as well as the eastern Ashkenazi participant whose earlier match defined the interval. Working backward from two modern pairs highlighted two Erfurt burials. On the same intervals, the search predicted agreement at reserved markers more often than shuffling people within comparison groups did.

Across 163 starting intervals the first search produced 36 matches outside the starting register. One further candidate emerged on the second search. At additional positions less sensitive to DNA damage, that person matched a Tàrrega man more closely than 23 of 47 peers from the same Belgian cemetery. The [candidate records](02_snowball/outputs/additions.tsv) preserve the interval, its original partners and the checks needed to assess a proposed link. The later burials remain leads for further comparison. The [maternal comparison](02_snowball/outputs/maternal.tsv) with documented communities in Mallorca and Portugal follows a separate line of evidence.

The [third study](03_blind/README.md) started from 54 additional medieval segments in 39 regions. We withheld population labels for the 1,449 people outside the original Behar sample of 325. Using both medieval relatives to select modern matches improved the reduction in expected conflicts at reserved markers from 13.47% to 16.18% compared with using one relative at a time. The target was the shared pattern inferred from the two medieval genomes. The extra gain from a second relative remained uncertain when we tested directly observed medieval alleles.

Only three people in the wider Behar sample matched a full segment, close to the shuffled expectation of 1.8. In a separate exploratory comparison of 467 Ashkenazi participants in the Bray study, four repeated short windows passed a further check for agreement among modern participants. Two came from the original Tàrrega–Erfurt pair on chromosomes 3 and 16. Different people matched each window. The data leave open whether they inherited a common chromosome copy.

To explore the first study, open the pilot HTML file locally in a browser. Select a modern panel and then a numbered public profile. The bars compare reported segment lengths per possible pair. The table beneath them lists overlaps involving two related medieval people. The chromosome 12 example shows the coordinates behind one such entry. All data are embedded, and the viewer works offline.

## How this model can grow

Each numbered study records its own evidence, prediction target, comparison models and checks. The [first prediction rule](model.py) takes training counts, modern panel labels, historical group labels and a symmetric matrix of measured genetic sharing. The [medieval data adapter](01_medieval/sources.py) handles the original file formats and the choice of one record per person.

| Evidence available from a primary study | How it enters a later comparison |
| --- | --- |
| A dated burial with a checked genetic record | Retain the date range, site, assay, quality record and alternative technical records under one person. |
| Pairwise sharing by chromosome | Use measured intervals to rebuild connections on training chromosomes. Keep evidence from different methods identifiable. |
| A complete search against a public modern panel | Record every searched pair, including zero detections, the detection threshold, the marker set and all reported coordinates. |
| A candidate overlap with two members of a family | Check the common physical and genetic span and the observed alleles. Preserve the possibility of a single shared copy. |
| A historical connection or population affinity alone | Keep it as context until a test establishes what it predicts. |

The first release covers seven people from Tàrrega and 24 from Erfurt. Norwich and older communities lack the same modern comparison in this release. A missing search must stay distinct from a search that found zero segments. A new numbered study can compare an updated model with this one on the same people and chromosomes, then evaluate performance separately on new data. Keep the original rule available for replay and register changes before scoring.

The [comparison of two relatives with each partner alone](03_blind/outputs/gain.tsv) now uses identical coordinates and eligible modern participants. The next independent test could use DNA from a newly studied relative to check the alleles predicted before that person entered the model. The third study reserved the new data from the Tàrrega burial recorded as ROQ12 for that purpose. Such a test requires evidence that the relative shared the interval and enough directly observed markers to evaluate it.
