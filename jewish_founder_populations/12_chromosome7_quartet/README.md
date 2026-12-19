# What does the chromosome 7 match say about French Jewish ancestry?

**Four participants share an unusual pattern of matches on chromosome 7. The evidence supports a connection between the Italian Jewish and western Ashkenazi samples. A specifically French connection remains unresolved.** The original roster distinguishes two western Ashkenazi participants and one French Jewish participant alongside one Italian Jewish participant. [Behar and colleagues, Figure 3](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf), group the French sample with western Ashkenazim. The French participant adds a fourth observation within that broader comparison.

Across the genome we examined [20,240 possible groups](outputs/opportunities.tsv) of one Italian Jewish participant and three people from the Ashkenazi samples, including the French subset. Only the chromosome 7 group had all six pairs matching across at least four common centimorgans in the original search. The overlap spans 8.90 centimorgans. The groups reuse people and segments, and the search identified this group before the present tests. Its uniqueness in the panel cannot supply a probability of chance discovery.

## Does the French sample stand out elsewhere?

We set aside the entire seventh chromosome and compared the ten Italian Jewish participants with each of three groups. Each match had to span at least eight centimorgans. A pair could have several matches.

| Comparison with Italian Jewish participants | People | Possible pairs | Pairs with a match | Matches | Matches per pair | Centimorgans per pair |
|---|---:|---:|---:|---:|---:|---:|
| French Jewish | 6 | 60 | 22 | 30 | 0.500 | 5.44 |
| Other western Ashkenazi | 9 | 90 | 22 | 31 | 0.344 | 3.47 |
| Eastern Ashkenazi | 9 | 90 | 20 | 22 | 0.244 | 2.37 |

The [French sample averaged 0.156 more matches per pair](outputs/totals.tsv) than the other western sample. That difference remained positive after dropping any one participant, removing the entire quartet, and changing the frequency estimates. Removing the quartet left 22 matches across 45 French–Italian Jewish pairs and 21 across 63 other western–Italian Jewish pairs.

The small samples limit interpretation. We tried all 5,005 ways to assign the French label to six of the 15 western participants. **1,507 assignments produced a difference at least as large in either direction** (30.1%). The [corresponding fraction](outputs/comparisons.tsv) for total shared length per pair was 20.2%. The measurements leave substantial uncertainty about whether the French subset differs from the rest of the western sample.

![Italian Jewish matches outside chromosome 7 and conflicts on the two halves of chromosome 7 in five additional Ashkenazi participants](figures/comparison.png)

## Do all four people share one continuous stretch?

All six original pairwise matches cover positions 4,539,599–8,567,347 on chromosome 7 in genome build GRCh37. We checked [all 429 array positions](outputs/original.tsv), including one absent from the earlier alignment. Every site permits a shared allele. Assuming sharing, 397 positions determine the allele. The first [incompatible markers](outputs/flanks.tsv) occur 0.45 centimorgans beyond the left endpoint and 0.60 beyond the right.

Predicting the required allele from just three participants gave between 378 and 381 predictions for the remaining person, depending on whom we left out. Each person carried the predicted allele at [every testable position](outputs/predicted.tsv). The same chromosome copy could carry those alleles throughout the stretch, or the matching copy could change along it.

The exact length depends on how we estimate allele frequencies. The [six pairwise searches](outputs/endpoints.tsv) gave the following results. The eight-centimorgan minimum applies to each pair separately. Their intersection can be shorter.

| Frequency estimate | Qualifying pairs | Shortest pair in centimorgans | Common span of six qualifying pairs in centimorgans |
|---|---:|---:|---:|
| Original pooled estimate | 6 | 9.126 | 8.90 |
| Separate French, western and eastern samples | 6 | 8.023 | 7.80 |
| Earlier combined eastern and western estimate, French separate | 6 | 8.057 | 7.83 |
| French included with western Ashkenazim | 5 | 7.985 | No qualifying intersection |

In the last comparison, one western–Italian Jewish match fell 0.015 centimorgans short. All 144 additional markers remained compatible. The complete six-pair result is sensitive to that cutoff.

We estimated each participant's two chromosome copies separately with the other three people absent. None met the continuity requirement across all three runs. [Known continuous examples](outputs/recovery.tsv) also passed just 17 times in 1,616 tests of 404 reference people in four roles. This poor recovery leaves physical continuity unresolved. The previous [medieval comparison](../11_repeated_haplotypes/README.md) found no qualifying medieval overlap for the original chromosome 7 trio. The present evidence supplies neither a date nor a migration route.

## A shorter stretch in a second Ashkenazi sample

Five of 467 participants in the Bray sample were previously compatible with the alleles required by the quartet on the markers shared by the two arrays. The five had four conflicts among 115 additional markers on their own array. A conflict means that one person carries two copies of one allele and another carries two copies of the opposite allele, so a single allele cannot be common to everyone at that position.

Of the ten possible trios among the five, only one passed the [additional marker check](outputs/subsets.tsv). Its three members had zero conflicts among 117 positions. We fixed that trio and tested [385 further markers](outputs/withheld.tsv) absent from both earlier grids. Five conflicts exceeded the 1% allowance. All five fell in the first genetic half. Across the original five candidates the same pattern appeared on both sets of markers.

| Additional markers typed in all five | First 4.45 centimorgans | Second 4.45 centimorgans |
|---|---:|---:|
| Earlier grid | 4 conflicts in 29 | 0 in 86 |
| Previously unused grid | 9 conflicts in 139 | 0 in 239 |
| Combined | 13 conflicts in 168 | **0 in 325** |

The [325 positions](outputs/halves.tsv) include 76 transversions. None of 5,000 [random sets of five](outputs/random_halves.tsv) had zero conflicts in either half. The five candidates were selected for local agreement, and nearby markers often travel together. The random sets provide context only. Outside chromosome 7, the five had ordinary [genetic similarity](outputs/relatedness.tsv). The [cross-array comparison](outputs/discordance.tsv) found no sign of duplicate samples.

**The five additional people could share a shorter stretch with one another.** Connecting that stretch to the quartet is harder. Only 65 second-half positions were typed in all nine people. Of those, 62 helped select the five candidates. The 325 additional positions are missing from the quartet's array. The observations therefore leave sharing across all nine people open.

The [design](DESIGN.md), [methods and reproduction instructions](METHODS.md), [decisions](outputs/decisions.tsv), [input manifest](outputs/inputs.tsv) and [vector figure](figures/comparison.pdf) accompany the results.
