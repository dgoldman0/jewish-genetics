# What changes in family and chromosome searches?

With the accepted panels and the 32 starting people fixed, the [threshold comparison](outputs/thresholds.tsv) measures how many relationships Discovery 0.8.3 can follow in each release. The search allows at most two intermediate people. It uses no hidden comparisons, local register or calendar overrides. No route from these starting people leaves the group.

| Minimum pair support | Direct contacts before | Direct contacts after | Missing comparisons reachable after | Of those, with previous results |
|---|---:|---:|---:|---:|
| Unrestricted | 97 | 97 | 319 | 92 |
| V0, nominated | 0 | 96 | 319 | 92 |
| V1, reproducible screen | 0 | 93 | 287 | 92 |
| V2 or higher | 0 | 0 | 0 | 0 |

The V0 search reaches the same missing pairs as the unrestricted search, although it has fewer shortest paths. The V1 search excludes the three contacts based on family and read nominations. Two more people become isolated, ROQ12 and I14898.AG. I14901.AG is isolated throughout. The thresholds describe evidence available for traversal. They cannot estimate the probability that any two people were related.

The [287 indirect pairs](outputs/indirect.tsv) have 775 shortest paths at V1. For 51 pairs the only linked result is an exploratory match. A further 41 have other results, including failed or sparse windows. The remaining 195 have no linked prior in this release. Some of them appear in tests involving modern participants. The column for backward windows counts those separately. An empty history leaves open the possibility that other studies examined the same pair.

### Which paths overlap on the same chromosome?

Discovery found [four shortest paths](outputs/overlaps.tsv) with an intersection of at least 4 centimorgans (cM) on the same genetic map. Each has a single intermediary. The two intervals can overlap on different copies of that person's chromosome. The last column repeats the intersection on the same path after applying the optional density and region filters to the original intervals.

| Chromosome | Endpoints | Intermediary | Intersection (cM) | With stricter filters (cM) |
|---|---|---|---:|---:|
| 14 | I14851.AG and ROQ7 | SB604.SG | 8.5892 | 8.5892 |
| 5 | I14903.AG and SB604.SG | SB676.SG | 10.8046 | 0 |
| 2 | I14897.AG.TW and SB676.SG | SB604.SG | 8.0137 | 0 |
| 3 | I13869.AG and SB604.SG | I14897.AG.TW | 6.4020 | 0 |

Study 17 had tested all four paths. We matched the endpoints, intermediary, exact genetic coordinates and both source intervals to its three-person table. The [input list](outputs/inputs.tsv) identifies that table and its generating script. The line numbers in the overlap table include the header. Study 17 required an imputed genotype probability of at least 0.99 for each of the three people. A site is incompatible when two people carry opposite homozygous calls. Chromosomes 2, 3 and 5 had 80, 11 and 44 such sites respectively.

The chromosome 14 interval connects Erfurt and Tàrrega through Norwich. It runs from 40,536,474 to 52,280,724 base pairs on GRCh37. All 2,129 sites, including 470 transversions, were compatible with one shared allele per site. These observations come from the original imputed data, so the search recovers an earlier finding. It supplies no independent replication.

Study 21 examined the same three people in a wider window (case L2b, 37.793–52 cM). One model favored a phasing error and the other favored a combination of events. The [sensitivity runs](../outputs/phase_review_sensitivity.tsv) changed the classification. Study 21 also examined the chromosome 5 group over the exact intersection (case L3b). Four of its five [validation checks](../outputs/validation_gates.tsv) failed. The order of alleles on the intermediary's two copies remains uncertain. The search tested shortest paths only and does not establish any new direct link.

### Previously proposed intervals

Both [Erfurt candidates](outputs/erfurt.tsv) remain reachable at V1 through other people. Discovery returns seven shortest paths for I13863.AG.TW and I14736.AG and three for I14847.SG and I14897.AG.TW. The top path in each case has zero continuous overlap. The prior results give the two partitions together, including the separate capture assay in the chromosome 1 test.

The [chromosome 6 inventory](outputs/chr6.tsv) shows five candidate records across three pairs. The two Tell Masaikh–Tàrrega records refer to the same physical span in different runs. The two Erfurt–Tàrrega records show how joining changes the extent. Only the three unjoined records share the same protocol here. These records supply no new measured link.

Run `python3 -B network_registry/review/search/verify.py` with the adjacent toolkit checkout and both archived releases present. The [input list](outputs/inputs.tsv) identifies the files. The verifier compares the measured rows, family records, membership, maps, identity table, lineage observations and projections. Source revisions changed the panel header and its digest. The family and lineage companions bind to that new digest.

Run `python3 -B network_registry/review/search/report.py` to create a searchable HTML snapshot and a download archive in the review's `work` directory. The report reads the pinned release and local replay tables. It needs no server, external scripts or live database.
