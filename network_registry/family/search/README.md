# What the updated network can find

The two closest genome-wide matches between the Qornet ed-Deir family and the connected medieval burials both involved **I14741 at Erfurt**. QED-7 ranked first and her relative QED-2 second across all markers. The scores were weak. On transversions QED-2 stayed second and QED-7 fell to 24th of 52. Neither comparison met the genome-wide screen.

This is a retrospective use of [existing measurements](../../../eastern_mediterranean/04_erfurt_connections/README.md) with the [new family records](../README.md). We knew about the chromosome 3 proposals before choosing the groups. The two highest scores share one person at Erfurt and a family in Lebanon. Treating them as independent discoveries would give us too much confidence in the connection.

## What we can ask across two disconnected groups

Genetic Network Discovery 0.6 can identify each connected group and [compare every person in one with every person in the other](https://github.com/dgoldman0/genetic-network-discovery/blob/d34c1b7079682d06f93b3def3bf88d8aef1dd5ed/PEDIGREES.md#compare-two-disconnected-groups). With measured links alone, the group containing I14741 comprised 25 people from Erfurt and Tàrrega. The family records bring in the daughter from grave 51 at Erfurt, making 26. The two other medieval starting people, I14901 and ROQ3, remain outside that group. The Mediterranean panel supplies the measured relationship between QED-2 and QED-7.

The ancient DNA project's [direct search between networks](https://github.com/dgoldman0/adna-cross-site-kinship/blob/031f568c6a50eb3365cddbb289d18896049096ab/09_network_bridges/README.md) compared people exclusive to one panel with those exclusive to the other. QED-7 occurs in both, so only QED-2 had a row against each medieval person in that search. Our earlier regional screen had [all 52 scores together](outputs/scores.tsv). We used that single fit throughout. The [design](DESIGN.md) keeps scores from the two fits separate.

| Genome-wide score across the 52 pairs | All markers | Transversions |
|---|---:|---:|
| I14741 with QED-7 | +0.882 | −0.098 |
| I14741 with QED-2 | +0.868 | +0.634 |
| Highest score | +0.882 | +1.071 |
| Mean after removing the highest pair | −0.061 | −0.251 |
| Mean after excluding both people from the highest pair | −0.035 | −0.327 |

Higher scores indicate fewer differences relative to the fitted background. The [regional selection rule](../../../eastern_mediterranean/02_historical_search/DESIGN.md) required at least 4.43 on all markers and 2 on transversions, alongside a mismatch ratio criterion. The strongest transversion comparison involved I13865 at Erfurt and QED-2. The [remaining scores](outputs/groups.tsv) offer little reason to infer unusually close sharing throughout the groups. We have no matched distribution of other complete families in this comparison. The rank measures position in this particular set.

The two leading all-marker comparisons retained their order with the daughter omitted. That makes their rank insensitive to the added family contact. A shared population background or the way the reference fits a particular sample could produce such an ordering. A distant inherited stretch could also leave little evidence across the genome. The [six-run test on chromosome 3](../../../eastern_mediterranean/17_qed7_six_runs/README.md) remains the more relevant observation for the proposed interval.

## What an extra intermediary buys us

We reproduced [the earlier dated search](https://github.com/dgoldman0/adna-cross-site-kinship/blob/3b83d9f0553ec80bab714452480d220826fe3b8c/10_dated_networks/README.md) for all 70 measured pairs in the Jewish panel. We then repeated it with the family records. Each trial hid every measurement and record for one pair. A recovery means that the remaining contacts gave us a reason to check the two people. Localization requires a continuous physical overlap of at least 4 centimorgans with a hidden segment on a shortest route.

| Evidence and maximum intermediaries | Open comparisons on the intact graph | Hidden pairs retrieved out of 70 | Hidden pairs localized |
|---|---:|---:|---:|
| Segments, one | 143 | 54 | 3 |
| Segments, two | 210 | 68 | 3 |
| With family records, one | 175 | 55 | 3 |
| With family records, two | 272 | 68 | 3 |

The [new shorter route](outputs/hidden.tsv) concerns the Erfurt mother I14850 and son I14853. Hiding their comparison used to leave a path through ROQ7 and I13863. The daughter I14898, sister of I14853, now supplies a single intermediary. The search also finds an additional path between ROQ7 and I14852 through I14736 and I13864. That route depends on the mixed evidence for I14736 with ROQ7. The earlier path through I13863 and I13864 remains available. Neither route recovers their shared stretch.

All three localizations come from the [same chromosome 10 trio](../../../historical_network/12_reconsideration/README.md), with ROQ4, I13862 and I14738 viewed from each side. The extra intermediary helps find pairs worth examining. A common chromosome copy still requires separate evidence. Even the longer search misses ROQ5 with I14740 and the two Hvar controls I33809 and I33893. Each hidden comparison disconnected its endpoints.

## How to use the two toolkits

For a family search, allow two intermediaries and inspect the calendar ranges. A mother and child can die in either order. Placement keeps its earlier-date rule and continuous interval requirement. Across disconnected groups a direct screen can supply the missing comparisons. The [six-panel family ranking test](https://github.com/dgoldman0/adna-cross-site-kinship/blob/b85b59a95acd4f918e827f215b62d007e89161d4/11_collective_matching/validation/README.md) recovered 145 of 148 family choices on all markers under both the strongest-match and two-match rules. Combining matches gained one choice on transversions. This gives little reason to increase a pair's rank solely because a relative also appears nearby.

For a selected trio, the [joint inheritance model](https://github.com/dgoldman0/adna-cross-site-kinship/blob/3b83d9f0553ec80bab714452480d220826fe3b8c/08_joint_pedigrees/README.md) uses marker observations from all three people to compare alternative pedigrees. Two strong pairwise matches can involve different copies in the middle person. This study used the path and group searches alone. The medieval and Roman dates leave many generations beyond the short pedigrees those templates represent.

## Reproduction

Run `python3 -B verify.py` here to check the 140 masked trials by independent path enumeration and recalculate the group summaries from the archived regional scores. With the four public repositories under one parent, `python3 -B verify.py --parent ../../../..` also replays the original code and checks all five tables against the [pinned inputs](outputs/inputs.tsv). Run `python3 -B run.py` to rebuild them with those sibling checkouts. The commands use Python's standard library, the portable release and compact public study records. They leave genetic measurements, queues and the release untouched.
