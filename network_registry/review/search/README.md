# What changes in family and chromosome searches?

With the accepted panels and the 32 starting people fixed, the [threshold comparison](outputs/thresholds.tsv) measures how many relationships Discovery 0.8.3 can follow in each release. The search allows at most two intermediate people. It uses no hidden comparisons, local register or calendar overrides. No route from these starting people leaves the group.

| Minimum pair support | Direct contacts before | Direct contacts after | Missing comparisons reachable after | Of those, with previous results |
|---|---:|---:|---:|---:|
| Unrestricted | 97 | 97 | 319 | 72 |
| V0, nominated | 0 | 96 | 319 | 72 |
| V1, reproducible screen | 0 | 93 | 287 | 72 |
| V2 or higher | 0 | 0 | 0 | 0 |

The V0 search reaches the same missing pairs as the unrestricted search, although it has fewer shortest paths. The V1 search excludes the three contacts based on family and read nominations. Two more people become isolated, ROQ12 and I14898.AG. I14901.AG is isolated throughout. The thresholds describe evidence available for traversal. They cannot estimate the probability that any two people were related.

Both [Erfurt candidates](outputs/erfurt.tsv) remain reachable at V1 through other people. Discovery returns seven shortest paths for I13863.AG.TW and I14736.AG and three for I14847.SG and I14897.AG.TW. The top path in each case has zero continuous overlap. The prior results give the two partitions together, including the separate capture assay in the chromosome 1 test.

The [chromosome 6 inventory](outputs/chr6.tsv) shows five candidate records across three pairs. The two Tell Masaikh–Tàrrega records refer to the same physical span in different runs. The two Erfurt–Tàrrega records show how joining changes the extent. Only the three unjoined records share the same protocol here. These records supply no new measured link.

Run `python3 -B network_registry/review/search/verify.py` with the adjacent toolkit checkout and both archived releases present. The [input list](outputs/inputs.tsv) identifies the files. The verifier compares the measured rows, family records, membership, maps, identity table, lineage observations and projections. Source revisions changed the panel header and its digest. The family and lineage companions bind to that new digest.

Run `python3 -B network_registry/review/search/report.py` to create a searchable HTML snapshot and a download archive in the review's `work` directory. The report reads the pinned release and local replay tables. It needs no server, external scripts or live database.
