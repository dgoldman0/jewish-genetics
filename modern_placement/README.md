# Modern placement against historical Jewish communities

[Open the offline explorer](01_medieval/figures/explorer.html) · [Read the medieval pilot](01_medieval/README.md) · [Inspect the registered comparison](01_medieval/DESIGN.md)

The first model describes where a modern public reference profile has candidate DNA matches among people buried at Tàrrega and Erfurt. It compares each profile with the other members of its panel and locates matches to medieval relatives on the same stretch of a chromosome. The burial records locate those medieval people in time and space. The genetic comparisons leave individual lines of descent unresolved.

**The network adds context at specific locations on a chromosome. Giving extra weight to medieval people who shared DNA with a match slightly reduced accuracy on other chromosomes.** The explorer therefore shows observed candidates and comparison rates. It gives no inferred rank to a medieval person on the strength of a network connection.

Open the HTML file locally in a browser. Select a modern panel and then a numbered public profile. The bars compare reported segment lengths per possible pair. The table beneath them lists overlaps involving two related medieval people. The chromosome 12 example shows the coordinates behind one such entry. All data are embedded, and the viewer works offline.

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

The next useful test is whether an overlap with a medieval pair predicts better agreement at unused markers inside that interval than equally long matches to comparable people. That question needs its own controls for shared ancestry, assay, coverage and the number of opportunities to overlap. It remains open.
