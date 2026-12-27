# How far back does the Tell Masaikh–Tàrrega match go?

**The segment length fits dates both before and after the start of the
Common Era.** R3359.SG was buried at Tell Masaikh in Syria in 680–827 CE.
ROQ4 was buried in Tàrrega in July 1348. If the two inherited one
continuous chromosome 6 segment, their common ancestor must have
lived by the time of R3359. Their [5.993-centimorgan match](../../historical_network/22_levant_medieval_jewish_geva/outputs/stage1_cluster_carriers.tsv)
offers little precision beyond the earlier burial.

## What changes the date?

The original scan accepted segments of at least 4 centimorgans (cM).
Only one medieval individual matched R3359 at that threshold here, so
this region needed a match of at least **5 cM** to reach follow-up.
The measured segment exceeds the first cutoff by 1.993 cM and the
second by just 0.993 cM. The smaller excess fits a much older ancestor
because each generation offers another opportunity for recombination
to shorten the inherited stretch.

![The same measured length produces broad curves peaking at 366 BCE for a 5 cM cutoff and 342 CE for a 4 cM cutoff.](figures/likelihood.png)

All five [test dates](outputs/dates.tsv) fall within the 95% confidence
intervals for both cutoffs under both sampling models. The table shows
the relative likelihood of the measured length **among segments that
passed the cutoff** in a chromosome scan. Each column uses its own
maximum as 1. To compare two dates, divide their entries within a column.

| Possible common ancestor | Initial scan, 4 cM | Follow-up, 5 cM |
|---|---:|---:|
| 1000 BCE | 0.431 | 0.925 |
| 500 BCE | 0.664 | 0.996 |
| 1 CE | 0.914 | 0.960 |
| 300 CE | 0.998 | 0.847 |
| 600 CE | 0.914 | 0.625 |

For the follow-up rule, 500 BCE fits only **1.6 times** as well as
600 CE. Before selection, an individual tract from 600 CE has a 20.4%
modeled chance of reaching 5 cM, compared with 0.40% from 500 BCE.
We do not know how many ancestral tracts were available from each time.
Consequently those survival rates alone cannot tell us how often either
date should occur among discoveries.

### What happened to the earlier 122 CE estimate?

We [reproduced it](outputs/replay.tsv). The earlier survey treated the
match as a segment through a particular position, used the 4 cM cutoff
and assigned 1300 CE to the medieval group. Only the Tàrrega comparison
contributed to that estimate. The Erfurt overlap was 3.888 cM. Replacing
1300 with 1348 moves the result to about 145 CE. Applying the 5 cM cutoff
with the same model moves it to about 574 BCE. The figure uses the
alternative appropriate to a scan that finds segments anywhere on a
chromosome. The earlier 122 CE estimate cannot identify a Roman-era
ancestor.

The [six disputed markers](../chr6_disagreements/README.md) have a
smaller effect here. Starting just past them removes 0.042 cM. Applying
that change even to the historical pair would move the peak of the
5 cM curve from 366 to 429 BCE. The four-person overlap could begin
later while the historical pair still shares the entire measured stretch.

## Did a mutation identify the shared copy?

The two modern Ashkenazi participants B0418 and B0462 helped specify
[257 bases](../chr6_reconstruction/README.md) on a possible shared copy.
After the last disagreement, 244 specified bases remain. The rarest of
these individual bases occurs on [537 of 5,008 chromosomes](outputs/alleles.tsv)
in 1000 Genomes (10.7%). The combination is much harder to find.

| Reference panel | People tested | Markers compared per person | Fewest conflicts allowing either copy | Fewest differences on one phased copy |
|---|---:|---:|---:|---:|
| 1000 Genomes | 2,504 | 244 | 10 | 30 |
| Human Genome Diversity Project | 929 | 234–241 | 9 | 34 |

The [search](outputs/carriers.tsv) allowed one difference. No reference
chromosome qualified across the full set of markers. The result held
when we dropped the first 250,000 bases and when we kept only the
Erfurt overlap. The primary transversion
check gave at least six differences on any single copy in either panel.
The public samples could miss carriers elsewhere. This result leaves the
continuity and population distribution of the proposed copy open.

### Dating rs1415483 in a separate sample

[GEVA](https://doi.org/10.1371/journal.pbio.3000586) estimates when a
mutation arose from modern chromosomes carrying the derived and ancestral
alleles. One marker, **rs1415483**, passed the separate test for studying
an allele within this interval. Its derived T occurs on 623 of 5,008
chromosomes worldwide in 1000 Genomes, including 28 of the 400 used for
dating. The [historical genotypes](outputs/evidence.tsv) are both
imputed C/T. The prior marker table has a single direct observation
at this site, a C in Tàrrega. The modern T/T genotype in B0462 requires T under
the sharing hypothesis.

The [joint GEVA median](outputs/ages.tsv) was about 112,000 years
with filtering and 36,500 years without it at an effective population
size of 10,000. Both estimates concern an old, widespread allele. They
give no date for the longer combination of alleles, a migration or a
connection between communities.

The [methods and checks](METHODS.md) explain the [design](DESIGN.md),
controls, uncertainty and reproduction steps.
