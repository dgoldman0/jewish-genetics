# Discovering and testing historical genetic connections

Starting with a dated burial, which other people can we find, and how often does the next comparison support the proposed connection? Each starting person sets the latest mean date for a new genome-wide search. The studies below test direct comparisons, searches through intermediaries and predictions made before the next result was available.

The [registry](../network_registry/README.md) supplies families and lineage observations to the shared collection. [Modern placement](../modern_placement/README.md) asks which of the measured intervals a present-day participant could share.

## Searching from dated burials

The [first search from dated burials](05_discovery/README.md) started from the 28 historical people on the paths involving Erfurt or Tàrrega. Screening 87,182 pairs with enough observed DNA yielded 104 candidate pairs. Three crossed between sites. All 104 pairs had overlapping date ranges. The search expanded the evidence around the starting people, especially in Avar-period Austria and Hungary. None of the original 17 pairs qualified as genome-wide kinship candidates.

The [prediction test](05_discovery/comparison/outputs/decisions.tsv) explains how far that expansion can take us. For each of six starting people, the partners found on other chromosomes predicted the starting person’s withheld DNA better than peers from the same site. Mismatch fell by 1.95 percentage points. Where the starting person's DNA was missing, using those partners to predict the original medieval match increased mismatch by 2.09 points. We keep a partner's own genetic evidence separate from any proposed connection to the medieval community.

## What a checked match adds

In the [medieval replay](06_replay/README.md), we replayed discovery from 25 medieval starting people with six pair checks each. Following checked matches let us reach an average of 3.36 people per start, up from 2.60 when we kept searching from the same person. Weighting the stretch shared with a partner gave no further gain. With a single budget of 36 checks from six Tàrrega burials, expansion recovered 12 distinct supported pairs compared with five for the fixed search. The seven extra pairs were all within Erfurt. When almost everyone could start a search, ranking the direct scores together found the most distinct pairs.

Of 47 arrivals through an intermediary, 22 had a supported direct match between the original and final people. Just [one path](06_replay/figures/trio.svg) had an interval in common across all three pairs. ROQ4 at Tàrrega and I13862 and I14738 at Erfurt share an overlap of 16.4 centimorgans on chromosome 10. Whether they shared one chromosome copy remains open. This distinction matters for tracing a modern match. A new partner can reveal more of the surrounding community even when the original connection ends with that partner.

The [cross-era forecast test](06_replay/forecast_evaluation/README.md) asked whether giving extra weight to a checked medieval match on the same stretch improved predictions for older people. Among 16 older genomes with enough data, both forecasts chose the same single pair with raw support at eight centimorgans in 48 top choices. Neither located the observed segment. The primary study's density and location checks retained no segment that long. At six centimorgans, five pairs passed those checks and raw verification. Neither shortlist contained any of them. The result supports keeping network expansion and prediction of a particular interval separate.

## Adding people as evidence becomes available

The [incremental search](07_incremental/README.md) can add a person from the registered public data and reuse earlier comparisons. Two Erfurt burials outside the original search gave the same 52 comparisons whether we added them later or included them from the start. Four people appeared on both shortlists. For each, the two searches favored different chromosomes. Those recurrences suggest where to check for connections. The [12 requests](07_incremental/outputs/queue.tsv) remain open.

The model stores every window score and rebuilds the history of each search from the available checks. With the archived checks, 79 of 150 requests came through another person. With the same measured DNA and all checks withheld, every request came from the starting person.

## Expanding the network

The [updated public network](10_network_update/README.md) includes 139 historical segments across 70 pairs. The 17 additional segments at the 12-centimorgan threshold all come from a single comparison pair on Hvar, outside the group reachable from the medieval starting people. Repeating the search for all 1,916 modern participants leaves 122 whose intervals continue through a measured historical link.

The [exploratory search](10_network_update/network/comparison.tsv) allowed segments from 6 to under 12 centimorgans that passed the same other checks. From the 28 medieval origins it reached four earlier people. Two modern pairs continued through one of them, a comparison individual buried in Rome. The other three earlier people include the individual from Blatné in present-day Slovakia. The 8.92-centimorgan match with the daughter at Erfurt was the only one of six new cross-era candidates to pass on both marker sets. The modern starts at Erfurt missed this stretch. The primary study found two close matches by [looking for this particular pattern in a separate modern sample](10_network_update/README.md#what-happened-on-chromosome-9).

The independent Genetic Network Discovery repository uses these public screens for both network expansion and placement along a particular chromosome interval. Its [automatic measurement test](11_calibration/README.md#how-much-of-the-search-ran-automatically) selected historical pairs and recomputed marker counts in batches. The test used archived imputed coordinates. The [first six live requests](09_network_discovery/README.md) concern other pairs and still await measurements.

## How often do shorter matches pass both checks?

The [calibration study](11_calibration/README.md) found a substantial excess of repeated historical matches even below 12 centimorgans. For medieval stretches from 8 to under 12 centimorgans, the pair-weighted rate of passing both marker checks was 42.7%, compared with 6.1% using other people from the same site, population stratum and assay. The cross-era sample had only ten intervals with measurable substitutes.

## Expanding the exploratory panel to 8–12 cM

The [8–12 cM exploratory panel evaluation](13_exploratory_8cm_panel/README.md) appends all 110 already-calibrated medieval 8–12 cM segments (80 pairs, 48 newly linked, 8 connecting Tàrrega and Erfurt) into a separate exploratory release (`254` links across `122` pairs; main `12 cM` network unchanged). Under 9,999 matched reassignments, single-hop reach gains remain largely geometric (`+63` monotone participants vs `+49.6` expected, `p = 0.0830`; `+59` undirected vs `+57.1` expected, `p = 0.4177`), whereas dual-carrier same-locus concordance more than doubles (`16` to `35` quartets, `+19` vs `+1.67`, `p = 0.0007`; `23` to `41` living participants, `p = 0.0007`) and removes the `I14903.AG` hub vulnerability (`16` quartets across `7` loci on holdout, `p = 0.0004`). All 19 newly added quartets across 5 new medieval pair-loci—including a second cross-site Tàrrega–Erfurt locus (`I14903.AG × ROQ2`, chromosome 4)—favor single-copy diploid inheritance on both all markers and transversions alone.

## Integrating medieval Norwich (`PRJEB55223`)

The [Norwich network integration](14_norwich_network/README.md) rebuilds a SHA-256-verified `GLIMPSE2` diploid archive and damage-masked `clean2m` callset for the two distinct, high-coverage `Pass`-release burials from Norwich (`SB605.SG` and `SB676.SG`, `1150–1250 CE`) and scores every `ancIBD >= 8 cM` segment against Erfurt and Tàrrega on the exact Study 10/11 reserved-marker partition. Admitting `25` passing `>= 12 cM` links (`14` pairs) alongside `main` (`164` total links) and `39` strict `8–12 cM` links (`23` pairs) alongside `exploratory_8cm` (`318` total links across `149` pairs; pinned baselines unchanged) doubles three-person historical loci from `3` to `6`, including a three-site triangle linking Norwich (`SB676.SG`), Tàrrega (`ROQ2`), and Erfurt (`I14903.AG`) on chromosome 4 (`0/2,602` three-way `GP >= 0.99` diploid conflicts). In `norwich_exploratory_8cm`, monotone modern reach increases from `188` to `222` living participants (`+34` vs `+19.4` expected under 9,999 matched reassignments, `p = 0.0213`, unchanged when restricted to 1-hop extensions), while 4-way diploid audits recover `48/87` zero-conflict Bray overlaps (`67/87` favoring single-copy inheritance on all sites and transversions) and isolate `15/87` opposite-homolog rejections led by `I14741.AG.TW > I14903.AG > SB676.SG` on chromosome 4.

## When another comparison is worth making

The [review of overlooked pairs](12_reconsideration/README.md) found a route back to one of the 26 supported pairs that the search from Tàrrega missed. Two people buried at Erfurt acquired a mutual contact in round 21. The complete archive records an 18.58-centimorgan match between them on a different chromosome from either of the two matches that suggested the comparison. The later quality filters retain the 18.58-centimorgan match and remove both clues.

When we hid each supported pair in turn, seven of the ten cross-site pairs had no mutual contact in the original network. With six checks per trial, alternating direct and network suggestions recovered 19 of 69 hidden pairs against 13 by direct screening alone. Under the later filters the figures were 10 of 56 against 11. Direct screening remains important for finding a first connection between communities. The review can identify comparisons to reconsider when new evidence arrives.

The [computing experiments](../acceleration/README.md) tested how to reuse existing measurements as new evidence arrived.
