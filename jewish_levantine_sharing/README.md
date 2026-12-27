# Jewish and Levantine sharing across time

**The strongest lead is a 5.993-centimorgan segment on chromosome 6.**
Two people in the public Bray Ashkenazi sample carry genotypes compatible
with both a person buried in Byzantine Syria and a Jewish person buried
in Tàrrega in July 1348. At all 269 sites tested jointly across two disjoint
marker sets, all four people could carry the same allele. Assuming a
shared copy, we [reconstructed its base at 257 sites](chr6_reconstruction/README.md).
Six disagreements with the estimated modern copy near the beginning
leave uninterrupted sharing across the full interval unresolved.
A [search for additional carriers](chr6_carriers/README.md) found
one modern person with two copies of the estimated modern allele at
all six disputed positions and all 12 previously open sites. The
[original reads](chr6_boundary/README.md) favor a shorter overlap in
Tell Masaikh than in Tàrrega. Its starting point remains uncertain.
The [comparison with medieval Erfurt](chr6_nested/README.md) identifies
a 3.23-centimorgan stretch where all three historical genotypes are
compatible at 725 required bases. Whether that stretch belongs to one
longer segment shared by the two medieval people remains open.

A separate genome-wide search found two earlier matches that the original
screen missed. One involves medieval Erfurt and Sidon. Neither survived
as evidence of a continuous segment when we checked the historical people
directly. We made no changes to the public networks.

## A. Which historical segments have compatible modern carriers?

We tested [eight regions](outputs/intervals.tsv) previously selected for
[dense modern comparison](../historical_network/22_levant_medieval_jewish_geva/README.md).
A second question came from eight overlaps between previously reported
historical segments and longer medieval-to-modern matches. Both sets include
the Syrian–Tàrrega region. They answer different questions, so we kept the
results separate.

A person carries two copies of an autosome. A medieval person can match
one person on one copy and a second person on the other. At a site where
one person has two copies of one allele and another has two copies of the
alternative, the two cannot share an unchanged copy there if both genotypes
are correct. Counting those conflicts tests a necessary condition for
sharing. Even zero conflicts can conceal switches between copies.

### The Syrian and Tàrrega comparison

The interval runs from 100,289,626 to 106,369,045 base pairs on chromosome 6
in genome build GRCh37. The historical people are **R3359**, buried at Tell
Masaikh in 680–827 CE, and **ROQ4**, buried in Tàrrega. Their overlap with
a Bulgarian Sephardic participant initially looked promising. The
[separate comparisons](outputs/individual_arms.tsv) explain why the
three-person interpretation fails. The modern participant had **zero
conflicts in 289 calls with ROQ4 and 32 in 273 with R3359**, seven at
transversions, which are less susceptible to characteristic ancient DNA
damage. Thirty conflicts fall among the 219 markers that specified the
historical pair's required allele.

The initial Bray screen found one candidate among 467 people. Restoring
the markers removed by the modern frequency and regional filters retained
that person and added two more. Here are their [full array results](outputs/bray_leads.tsv)
and [checks on other markers](outputs/withheld.tsv). Identifiers are study codes.

| Bray participant | Conflicts at required alleles | Conflicts with both historical people on withheld sites |
|---|---:|---:|
| B0462 | 0 / 153 | 0 / 94 |
| B0418 | 0 / 149 | 0 / 93 |
| B0324 | 1 / 151 | 2 / 95 |

Both additional conflicts in B0324 were transversions. B0418 and B0462
had no opposing homozygotes across **776** jointly observed modern sites
outside the historical marker map. Of 108,811 Bray pairs, 401 also had
zero conflicts there. Both historical people had high-confidence imputed
calls at 92 of the 776 sites. All four were compatible at those 92 and
at [177 sites on the original map](outputs/copy_counts.tsv), including
56 transversions across the two sets.

Among [503 European comparison genomes](outputs/european_controls.tsv),
none came within one conflict at the 153 Bray markers. That comparison
supports taking the lead seriously. It cannot establish population
specificity after selection. The [four-person phase test](outputs/copy_phase.tsv)
gave different explanations depending on which historical person supplied
the phased genotypes. The same procedure failed to recover uninterrupted
sharing in a known chromosome 4 control. Its sensitivity is therefore
insufficient to decide whether one inherited copy spans the interval.

### Reconstructing the possible chromosome 6 copy

The [marker sequence](chr6_reconstruction/outputs/sequence.tsv) separates
what the genotypes require from the estimated arrangement of alleles
on the two modern copies. At 196 markers, each pair on its own fixes the
same base. Only the historical pair fixes another 35 and only the modern
pair another 26. All four people have both alleles at the remaining 12.

We then estimated each modern person's two copies separately. The
selected modern copies agreed at 774 or 775 of 776 additional markers
in all three runs. At the 35 sites where the historical genotypes could
decide between the two modern alternatives, the estimated modern base
agreed at 29. All six disagreements involved the Tell Masaikh genotype
within the first 114,000 base pairs. The [original Tell Masaikh reads and
alternative assignments](chr6_disagreements/README.md) favor taking this
local difference seriously. Reads cover four disputed sites and support
the Tell Masaikh base at each one. Using both modern people's other
copies at the start fits all 269 markers. Keeping the original copies
also works if the Tell Masaikh overlap begins later. The
[control experiments](chr6_reconstruction/README.md) explain why the
proposed modern bases at the 12 open sites remain tentative.

### What do additional people tell us?

Bray participant B0047 has identical alleles on both copies at
[1,039 of 1,040 called markers](chr6_carriers/outputs/modern_proxy.tsv).
Across the full interval the historical pair fixes a base at 236 of
B0047’s called sites. The only disagreements are the same six at the
start. Removing B0047 and six other participants from the phasing
background leaves all six modern estimates unchanged.

In the shorter window from 100,448,757 to 106,369,045, B0047 and
B0168 are compatible with all four original people at all 251 jointly
tested sites. Under the sharing hypothesis, B0047
[determines all 12 previously open bases](chr6_carriers/outputs/conditional.tsv).
This gives direct support for the combination of modern alleles while
leaving the historical extent of sharing open.

A [replay on five other chromosomes](locus_replay/README.md) suggests
how to investigate the six disagreements. Starting from medieval pairs,
we ranked a previously recorded third person among the first three
candidates in six of seven comparisons, and in all seven when we
searched shorter windows. Within those windows all 38 genotype
conflicts fell beyond one end of the recorded three-way overlap.
The overlap estimates and genotypes share inputs.

### Does the Tell Masaikh match start later?

In the [original DNA reads](chr6_boundary/README.md) we compared a
million bases on each side of the last disagreement, excluding all six
disputed markers and 54 linked sites. Relative to European chromosomes
at the same covered sites, agreement with B0047 increased by 5.9
percentage points in Tell Masaikh and fell by 11.1 points in Tàrrega.
Of 1,006 comparison chromosomes, 77 gave at least as large a difference
between the two changes. The direction held when both people were
restricted to the same markers. The increase in Tell Masaikh alone
weakened on transversions. The reads favor a shorter overlap in Tell
Masaikh but cannot locate a recombination.

Seven modern participants, including B0047, have compatible genotypes
across the next 5,965,531 bases. Three could carry either six-site
version. We estimated each of those three people's chromosome copies
without using the other close matches. In [all nine runs](chr6_boundary/outputs/refit.tsv)
the copy matching B0047 more closely over the later stretch also
carried the B0047 version at all six disputed sites. The
historical search using B0047 with each original modern participant
found no additional person meeting the continuity requirement.

### Does the same chromosome copy connect Tell Masaikh, Tàrrega and Erfurt?

At the [six disputed sites](chr6_nested/outputs/six.tsv) the comparison
between ROQ4 from Tàrrega and I13865 from Erfurt favors the version
observed in B0047. Both medieval genotypes also allow the Tell Masaikh
version on their other copies. The local comparisons with R3359 favor
that arrangement. The sites precede the reported Erfurt–Tell Masaikh
segment and the original reads cannot establish how the copies continue.

The [13.34-centimorgan Tàrrega–Erfurt match](chr6_nested/README.md)
combines two calls of 9.23 and 3.79 centimorgans. Most of the
three-person overlap lies in the shorter call. The gap disappears
when we exclude less certain genotypes, but removing the same markers
also hid genuine interruptions in simulations. The original reads
lack the power to resolve continuity. The evidence leaves open whether
the two medieval people inherited an older shared stretch through a
more recent common ancestor.

### Can we date the chromosome 6 match?

The [dating tests](chr6_dating/README.md) found no matching chromosome
among 3,433 people in two reference panels, even after excluding the
six disputed sites and the intervening sequence. The one mutation
eligible for a separate age estimate occurs on 12.4% of chromosomes
in 1000 Genomes. It cannot identify the shared stretch.

The historical pair's segment had to reach 4 centimorgans in the
genome scan and 5 centimorgans for follow-up. Changing which cutoff
we use moves the most likely date of the common ancestor by about
700 years. Both calculations allow all five dates tested from
1000 BCE through 600 CE.

In the [search of 13,706 historical people](chr6_carriers/README.md#did-anyone-earlier-match),
I13865 from Erfurt ranked first with both frequency references.
The best earlier profiles came from Denmark and Siberia. Neither
establishes a continuous match, and the final test also missed every
simulated full insertion. We retain the earlier dating limits.

### The other historical regions

One Behar Ashkenazi participant passed the chromosome 2 screen for
**I11095 from Tell el-Hesi and ROQ4**. Against the other medieval match,
I13863 from Erfurt, that participant had four conflicts including one
transversion. The evidence still leaves the two
[Tell el-Hesi comparisons](../historical_network/24_tell_el_hesi_direction/README.md)
separate. At the chromosome 17 overlap involving Chhim and Tàrrega, the
Turkish Sephardic participant had zero conflicts at 44 required alleles.
One half had no informative transversions. Four of the eight prior overlaps
had enough markers for the split test. None passed the full screen.

For each core the table counts people who passed at least one template
out of everyone with enough markers for at least one test. Positions are
in millions of base pairs (Mb).
The Bray column uses the original filtered array. The
[additional Bray tests](outputs/bray_full.tsv) are separate. A dash means
there was insufficient coverage for everyone on that grid.

| Historical anchor and chromosome | Behar | Bray | Dense modern genomes |
|---|---:|---:|---:|
| Tell el-Hesi, 2 at 237 Mb | 1 / 487 | — | 0 / 159 |
| Ej-Jaouze, 2 at 193 Mb | 5 / 487 | — | 12 / 159 |
| Tell Masaikh, 4 | 10 / 487 | — | 10 / 159 |
| Soqotra comparison, 5 | — | — | 23 / 159 |
| Tell Masaikh, 6 | 0 / 487 | 1 / 467 | 0 / 159 |
| Chhim, 9 | 0 / 487 | — | 0 / 159 |
| Chhim, 13 | — | — | 2 / 159 |
| Chhim, 17 | — | — | 14 / 159 |

The [population counts](outputs/populations.tsv) place some positive
results in European controls as well as Jewish and Levantine communities.
Marker density matters. When we reduced the dense genomes to Behar sites,
[six person–template comparisons passed](outputs/calibration.tsv).
Additional markers contradicted five of the six. Counts on different
platforms cannot be read as population prevalence.

## B. Can modern pairs take us farther back?

We searched for modern pairs compatible across a 12-centimorgan (cM)
window and tested the alleles they could share against the same 42
historical people. A start is one modern pair at one window. An entry is
a retained match between a start and one historical person. This search
uses no nominations from A. It recovered [both Norwich controls](outputs/control.tsv)
and [all prior Behar and Bray starts](outputs/replay.tsv).

| Modern panel | People | Pair windows | Windows reaching anyone | Historical entries |
|---|---:|---:|---:|---:|
| Behar | 487 | 8,691 | 195 | 199 |
| Bray | 467 | 26,052 | 1,736 | 1,912 |
| Dense genomes on the Behar grid | 159 | 5,258 | 144 | 147 |

Of 1,680,042 possible [start–person tests](outputs/callable.tsv),
1,475,237 had sufficient markers in both halves. Differences in the
number of starts dominate raw totals. In Behar, 29,736 eligible pairs
with one Jewish and one Levantine participant produced just three starts
and no historical entries.
Within the same panel, Jewish pairs produced 817 starts and Levantine
pairs 7,592. The mixed comparison has little power.

Of 40,001 starts, 2,075 reached at least one historical person. The
[cross-platform identity check](outputs/overlap.tsv) flagged 128 people
represented in both Behar and the denser panel. Collapsing those rows by
person and window leaves [35,290 starts and 1,966 with a match](outputs/deduplicated.tsv).
Thirteen starts reached both a primary medieval Jewish person and a
primary Levantine person. The Palestinian pair on chromosome 7 occurred
twice, leaving **12 distinct pair windows**. None of the [short-region
leads](outputs/start_checks.tsv) produced a historical entry overlapping
its region. A 12 cM search has limited sensitivity to a 6 cM segment.

### Following measured links

The [main Jewish network](outputs/routes.tsv) yielded 324 paths from 253
starts under the toolkit's calendar rule. In 60 paths the start already
matched the endpoint directly. The alternative Levant panel yielded 27
paths, 17 between the Tell el-Hesi sisters and ten between the Soqotra
individuals. These are interval overlaps through measured links within
each map. They do not connect the two maps or establish descent.

### Testing an earlier person on markers absent from the arrays

The toolkit's [backward test](outputs/backward_summary.tsv) evaluated
237 earlier comparisons. Of 32 passing paths, 30 had already reached the
strong two-half threshold. Twenty-four of those 30 repeated the same
Tàrrega–Norwich comparison at overlapping windows.

| Modern pair | Historical intermediate → earlier person | Interval | Peer comparisons at least as close, all markers / transversions |
|---|---|---|---|
| B0020 and B0083 | Erfurt I14904 → Sidon SI-45 | Chr 2, 217–229 cM | 32 / 135 and 23 / 135 |
| B0267 and B0309 | Tell Masaikh R3361 → Tell Qarassa syr013 | Chr 10, 37–49 cM | 5 / 135 and 39 / 135 |
| B0069 and B0414 | Tàrrega ROQ3 → Tell Masaikh R3361, already strong | Chr 15, 77–89 cM | 4 / 135 and 15 / 135 |

The two new paths are the first two rows. Neither permitted a calibrated
exchange. Only two comparable Erfurt people had dates strictly later than
the end of the Sidon interval, and the Syrian intermediate lacked enough
same-site peers. Among all 182 opportunities below the original strong
threshold, 109 had too few peers and five had incompatible date ranges.
**None of the remaining 68 passed** the full test. The
[999 exchanges](outputs/exchange.tsv) gave no evidence that the actual
intermediate improved the result. This comparison cannot assign either
new path an individual probability.

![Historical comparisons against 135 peer checks per window](figures/historical_comparisons.png)

In the [direct genotype check](outputs/consistency.tsv), the Erfurt and
Sidon pair had 69 opposing homozygotes at 2,368 jointly called sites,
including 11 transversions. The Syrian pair had 73 at 2,514 sites,
including 12 transversions. Even the chromosome 15 comparison had 45
at 2,138 sites, five at transversions. These discrepancies argue against
an intact copy spanning each 12 cM window. Shorter sharing remains possible.
The Sidon comparison retains its [earlier quality limitations](../historical_network/24_tell_el_hesi_direction/README.md).

The [registered design](DESIGN.md), [methods and reproduction notes](METHODS.md)
and [input hashes](outputs/inputs.tsv) distinguish the original tests from
the follow-up checks.
