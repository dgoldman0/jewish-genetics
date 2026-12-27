# How far does the chromosome 6 match extend in Tell Masaikh?

**The reads favor a shorter overlap in Tell Masaikh than in Tàrrega.
They leave the exact start unresolved.** Tàrrega agrees unusually well
with the modern reference to the left of the six disagreements. Farther
along chromosome 6, Tell Masaikh, Tàrrega and Erfurt all show excess
agreement with that reference. The change in Tell Masaikh alone is
modest and depends on the markers used. The evidence for how the
modern alleles fit together is stronger.

The [earlier reconstruction](../chr6_reconstruction/README.md) identified
six sites where the estimated chromosome shared by two modern people,
B0418 and B0462, disagrees with the genotypes of R3359 from Tell
Masaikh in Syria (680–827 CE). ROQ4, from the
July 1348 mass grave at Tàrrega, could carry either allele at each site.
The new reference is B0047, a participant in the public Bray Ashkenazi
sample with identical alleles on both copies at 1,039 positions in
the interval. Both copies carry TGCGAG at the six separated sites.
The Tell Masaikh estimate is CTTAGA. One explanation is that the match
in Tell Masaikh begins farther along the chromosome. Another is that
the original modern pair's six alleles were assigned to the wrong copy.

## What remains after excluding the six sites and 54 linked markers?

We compared the original reads with B0047 in the million bases on
each side of the last disagreement at position 100,403,514 on GRCh37.
Each site covered by a person's reads counts equally. Some alleles
are much more common than others. We therefore compared the agreement
we saw with the agreement expected for a European reference chromosome
at those same positions. The table gives the excess in percentage points.
Left and right refer to lower and higher coordinates.

| Person | Left, sites | Left, excess | Right, sites | Right, excess | Change |
|---|---:|---:|---:|---:|---:|
| Tell Masaikh R3359 | 101 | +4.5 | 64 | +10.4 | +5.9 |
| Tàrrega ROQ4 | 109 | +18.6 | 87 | +7.4 | −11.1 |
| Erfurt I13865 | 33 | +15.0 | 33 | +19.4 | +4.5 |

The [difference in changes](outputs/difference.tsv) between Tell
Masaikh and Tàrrega is **17.0 percentage points**. More of it comes
from Tàrrega. The distinction between raw and excess agreement matters.
In Tell Masaikh, raw mismatch with B0047 rose from 21.0% to 25.8%.
Expected mismatch rose more, from 25.5% to 36.2%. The right side is
more distinctive despite the larger fraction of mismatches.

Restricting both people to exactly the same 45 sites on the left
and 39 on the right gives the clearest comparison. On the left,
Tàrrega exceeds expectation by 15.4 points and Tell Masaikh by 1.2.
On the right, Tell Masaikh exceeds it by 18.2 points and Tàrrega by
7.6. This gives a **24.8-point difference in changes**. The common
background cancels in this comparison. Replacing B0047 with each
of 1,006 European chromosomes gave a difference at least as large
for 77 chromosomes in the primary test and 59 on the common sites.
These are descriptive counts for a preselected region.

![Allele counts in the three historical people and changes in agreement with B0047 across the last disputed marker](figures/reads.png)

### How precisely can we locate a change?

The direction persisted when we removed the entire disputed stretch
(15.6 points), trimmed two bases at each read end instead of seven
(13.4 points), or used all 5,008 comparison chromosomes (16.3 points).
Omitting each quarter of a million bases in turn gave differences of
9.4 to 21.5 points. Within the disputed stretch itself, after the
exclusions, all 36 Tàrrega observations across 11 sites agreed with
B0047. Tell Masaikh had only six observations at five sites there.

Two checks limit the interpretation. On markers outside the original
discovery grid, the Tell Masaikh increase shrank to 0.3 points.
On transversions, which are less sensitive to typical ancient DNA
damage, it was 1.3 points and changed sign in two of the eight
window omissions. Only 13 transversions were covered to the right
in Tell Masaikh and 16 in Tàrrega, with five in common. The
[quarter-million-base windows](outputs/windows.tsv) also vary.
Immediately to the right, excess agreement in Tell Masaikh was
17.3 and 17.6 points in the first two windows, then −17.0 at just
nine covered sites in the third. The observations do not establish
a sharp or continuous transition.

### What do the original alleles show?

At the [six individual markers](outputs/version_sites.tsv) Tell
Masaikh has one usable observation at each of four positions. All
four agree with the Tell Masaikh estimate. At 18 of the 54 linked sites
another 22 observations agree with it and none with the alternative.
Tàrrega has both alleles at four disputed positions. At 100,337,956
both observations match B0047. At 100,353,268 no read qualified.
The [linked sites](outputs/versions.tsv)
also show both alternatives in Tàrrega. These observations cannot
tell us which of the two Tàrrega copies continues into the later region.

The two Tàrrega archives appear to overlap extensively. **We counted
the larger file alone.** Every capture count was matched or exceeded
in that file. The [planned sum](LIBRARY_CHECK.md) changes the main
difference by less than 0.001 percentage points. At sites with at
least three unanimous reads and two agreeing sources for the original
allele, all observations agreed with the expected base. This check
covered 30 sites in Tell Masaikh, 1,031 in Tàrrega and 64 in Erfurt.
The [transversion checks](outputs/identity.tsv)
at this depth were sparse for Tell Masaikh and Erfurt.

### Where does Erfurt fit?

I13865 from Erfurt (1250–1400 CE) had only three transversions
in the right window, below the five required. The [earlier survey
overlap](../chr6_carriers/README.md#what-does-the-erfurt-overlap-cover)
begins more than two million bases later and runs from 102,609,098
to 106,350,725. Within that interval Tell Masaikh, Tàrrega and Erfurt
exceeded expected agreement with B0047 by 14.7, 14.3 and 16.0 points
at 282, 281 and 84 covered sites respectively. All three also showed
excess agreement on transversions there. Each person's reads sample
both copies and the covered sites differ. Erfurt supports looking
at that later stretch separately. It cannot locate the earlier change.

## Do other people have either version on the long stretch?

The [modern comparison](outputs/recurrence.tsv) starts one base
after the disputed sites and runs for 5,965,531 bases. At 1,009
positions B0047 has the same allele on both copies. Each person in
the comparison has calls at 95% or more of these sites. A person
can match at every site by switching between their two chromosomes.

| Panel | People allowing the B0047 allele throughout | Fewest opposing homozygotes |
|---|---:|---:|
| Bray Ashkenazi sample | 7 of 467 | 0 |
| 1000 Genomes | 0 of 2,504 | 73 |
| Human Genome Diversity Project | 0 of 929 | 78 |

The [seven Bray participants](outputs/bray.tsv) are the same seven
identified by the [earlier carrier search](../chr6_carriers/outputs/bray.tsv).
They include B0047 itself
and the original B0418 and B0462. All seven allow the B0047 string at
the six sites. Only three have both alleles at all six and could also
carry the Tell Masaikh string. Across the archived Beagle estimates
and the [new runs](outputs/refit.tsv), we picked each person's closer
copy using only the later sites. It carried the B0047 string in every
run. The table gives the differences on the two estimated copies in
the new runs, which excluded the other close matches from phasing.

| Person with both possibilities | Later sites called | Differences on the TGCGAG copy | Differences on the CTTAGA copy |
|---|---:|---:|---:|
| B0418 | 982 | 2–4 | 269–271 |
| B0430 | 1,004 | 0 | 392 |
| B0462 | 1,004 | 0 | 266 |

For B0430 those 392 differences include 98 transversions. The result
was identical in all 12 [archived estimates](outputs/phase.tsv) and
the three new runs. B0418 had one or two differences on the closer
copy in the earlier runs. Removing the other matches increased that
number slightly but left the choice of six alleles unchanged. That makes
it less likely that Beagle assigned the modern string because it could
use the other close matches. The same genotypes and algorithm underlie
every run, so a shared phasing error remains possible. We found no
convincing modern copy carrying CTTAGA on the long B0047 background.

### How distinctive is a shorter match?

The [same apparent start](outputs/repeated.tsv) occurred in six
people in each of the three panels. In each case the last incompatible
marker was at 100,403,514 and the next typed compatible marker at
100,427,881. All allowed CTTAGA and matched B0047 across the first
250,000 later bases. **None still matched at 500,000 bases.** In 12 of the 18
panel entries the [next conflict](outputs/brackets.tsv) fell at the
same marker, 100,743,755. Of the phased comparison chromosomes, just
one in 1000 Genomes and none in the Human Genome Diversity Project
reproduced the two bounds and
the short match. Counts of people allow switches between copies.
The repeated pattern at the available markers cannot identify a
common recombination event. We also lack a direct Tell Masaikh read
at 100,403,514 itself.

## Does the historical collection extend the match?

The previous chromosome search identified B0047 through a different
modern pair involving Erfurt. We could therefore use two modern pairs
as queries without specifying an ancient person's alleles. The
[consensus search](outputs/historical_summary.tsv) tested B0047 with
B0418 and B0047 with B0462 against 13,706 historical people, using
two frequency groups. In each run 9,109–9,220 people had enough data
and five to seven passed both halves. Tàrrega was absent from the
collection. Tell Masaikh passed two of the four comparisons.

[Four people passed all four initial screens](outputs/historical_review.tsv).
One was the known Erfurt comparison. The others came from Barç,
Peschany-4 and Dinggong. None passed the continuity check, which
also had [poor sensitivity in prior tests](../chr6_carriers/README.md#did-anyone-earlier-match).
The [historical marker map](outputs/historical_grid.tsv) can test only
three of the six sites and three of the 54 linked markers. Even a
perfect ranking could not identify either full string. The additional
names are leads for checking partial matches. They supply no reliable
earlier date or geographical origin for this segment.

The [methods and reproduction notes](METHODS.md) explain the
[primary design](DESIGN.md), [separate phasing test](PHASE_CHECK.md),
[public inputs](outputs/inputs.tsv) and limitations of the comparison.
