# Does chromosome 6 preserve two periods of shared ancestry?

**The strongest candidate for sharing among all three people spans
3.23 centimorgans. We cannot yet tell whether the people buried in
Tàrrega and Erfurt inherited that material from a more recent common
ancestor.** The original 13.34-centimorgan medieval match crosses
a gap where the two medieval genotypes appear to disagree. Those
estimates are uncertain. The
software can produce the long match both when inheritance is continuous
and when the two sides have different histories.

The comparisons involve three [public historical samples](outputs/samples.tsv).
ROQ4 came from the July 1348 mass grave at Tàrrega in Catalonia.
I13865.AG came from the Jewish cemetery at Erfurt in Thuringia and
has a published range of 1250–1400 CE. R3359.SG came from Tell Masaikh
on the Middle Euphrates in Syria, dated to 680–827 calibrated CE.
The earlier burial gives us a time by which a copy shared through
common descent would have had to exist. The burial place alone cannot
locate its origin or tell us the person's community.

## What makes the medieval match look longer?

The program ancIBD looks for segments of DNA inherited from a common
ancestor. It can join nearby stretches of support for a match.
At the [original follow-up settings](outputs/segments.tsv), the
Tàrrega–Erfurt match contains the entire 5.99-centimorgan (cM)
Tàrrega–Tell Masaikh match. A centimorgan measures genetic distance.
The Erfurt–Tell Masaikh match starts 2.04 cM later and ends 0.07 cM
earlier. If one ancestral copy accounts for the whole Tàrrega–Tell
Masaikh stretch and the medieval pair shares that same copy throughout,
both matches to Tell Masaikh must cover it. At least one reported
boundary or copy assignment would have to change.

![The unmerged medieval calls span 9.23 and 3.79 centimorgans. Requiring 99 percent genotype confidence gives one 13.58-centimorgan medieval call and shifts the Erfurt match to Tell Masaikh to the left.](figures/matches.png)

Both panels show the same three pairs with joining switched off.
Panel A uses all the [original markers](outputs/reported.tsv).
Panel B shows the [unmerged calls](outputs/filter_map.tsv) at the
[59,850 of 75,864 chromosome 6 markers](outputs/confidence.tsv)
where all three genotypes have at least 99% estimated probability.
The marker filter also moves the ends of the matches.

With the original markers, ancIBD joins a 9.23 cM match to a 3.79 cM
match across a 0.31 cM gap. Only 0.345 cM of the longer piece overlaps
both Syrian comparisons. **The shorter piece supplies 3.229 cM of
three-way overlap**, spanning chromosome 6 positions 103,486,590 through
106,350,725 on the GRCh37 map. On its own, this 3.79 cM medieval match
is shorter than either match to Tell Masaikh. The argument for a younger
medieval ancestor from relative length depends on crossing the gap.

### What happens inside the gap?

At [nine of the 52 markers](outputs/gap.tsv) the estimated genotypes
give Tàrrega two copies of one allele and Erfurt two copies of the
other. At each of those markers the Tell Masaikh estimate includes both
alleles. The two comparisons to Tell Masaikh therefore have a way to
agree separately while following different copies. Across the gap they
prefer different copies in Tell Masaikh at [38 of 48 positions](outputs/confidence.tsv)
where both give a clear preference.

All nine Erfurt estimates fall below 95% genotype probability.
[Omitting just those nine markers](outputs/gap_omissions.tsv) restores
one continuous medieval call. Omitting the other 43 leaves the gap.
Of the nine, only two have usable original reads from both medieval
people. Tàrrega has seven and six observations respectively. Erfurt
has a single opposite base at each, too little evidence to tell whether
the second Erfurt copy could match Tàrrega. Both are transitions, the
class of change most vulnerable here to ancient DNA damage.

A [chromosome-wide filter](outputs/confidence.tsv) at 95% confidence
also closes the gap. At 99% the left endpoints of the two Syrian
comparisons come within 0.003 cM, although the right endpoints differ
by 0.45 cM. That change could reflect the removal of errors or the
loss of informative markers. In [120 clean simulations](outputs/join_recovery.tsv)
with separate medieval matches on different copies, the survey reported
a single long match every time. Even before joining, 57 appeared
continuous. Of the other 63, [26 became continuous](outputs/mask_recovery.tsv)
after removing the same sites lost to the 99% filter. The unfiltered
drop in support was at least as deep as observed in 35 of the 120
separate examples and none of 120 uninterrupted examples. These
simulations omit correlated errors in genotype estimation, a plausible
cause of a gap in a real uninterrupted segment.

## Which bases could the three people share?

The [reconstruction](outputs/sequence.tsv) records the bases required
if a shared copy exists. When one person has two copies of a base, the
other person must carry that base somewhere. When both carry both
alternatives, their genotypes alone leave the shared base open. Across
the full medieval span 4,180 markers meet 99% genotype confidence in
both people. They specify 3,648 bases, leave 532 open and exclude
sharing at none. The confidence rule removes the nine conflicts.

| Three-person region | Markers called in all three | Bases specified by the medieval pair | Of these, compatible with Tell Masaikh | Additional bases specified by Tell Masaikh |
|---|---:|---:|---:|---:|
| Original 3.888 cM overlap | 942 | 852 | 852 | 23 |
| Left 0.345 cM piece | 118 | 102 | 102 | 0 |
| Right 3.229 cM piece | 798 | 725 | 725 | 23 |

The first row includes 26 qualifying positions inside the gap.
In the full overlap the three genotypes jointly specify 875 bases and
leave 67 open. The agreement includes [160 of 160 transversions](outputs/reconstruction.tsv).
At 99.9% genotype confidence all 657 testable bases still agree.
Across the wider 5.99 cM Tàrrega–Tell Masaikh interval there are
[four conflicts](outputs/conflicts.tsv) in 1,244 tests. All four would
require Tàrrega to use different copies with its two partners. All lie
outside the 3.888 cM overlap. None survives the 99.9% threshold or
has a qualifying Tell Masaikh read after trimming seven bases.

The harder question is whether each person uses **the same chromosome
copy** in both comparisons. At 610 of 1,284 markers in the original
overlap all three comparisons give clear copy assignments. At
[586 of those 610](outputs/orientation.tsv) each person uses the same
estimated copy with both partners, including 119 of 123 transversions.
The 24 exceptions form [one run](outputs/runs.tsv) from 104,521,604
to 104,602,973. The assignments differ in Erfurt and Tell Masaikh.
In the right piece alone [471 of 495](outputs/right_orientation.tsv)
agree. Neighboring positions draw on much of the same evidence.

### What explains the six earlier disagreements?

At the start of the longer Tàrrega–Tell Masaikh interval the two
medieval people have identical estimated genotypes at [42 consecutive
markers](outputs/diploid.tsv). At 16 they both carry both alleles.
These include [all six sites](outputs/six.tsv) where the earlier
historical reconstruction differed from the estimated modern copy.
The following strings give bases at those six separated positions
in increasing coordinate order.

| Comparison | Tàrrega | Erfurt | Tell Masaikh |
|---|---|---|---|
| Medieval pair | TGCGAG | TGCGAG | — |
| Tàrrega with Tell Masaikh | CTTAGA | — | CTTAGA |
| Erfurt with Tell Masaikh, local estimates only | — | CTTAGA | CTTAGA |

The medieval comparison favors the version observed on both copies of
[modern Bray participant B0047](../chr6_boundary/README.md). Each
comparison with Tell Masaikh favors the other medieval copy. Both
patterns can therefore coexist in the medieval genotypes. This gives
a specific explanation for the six differences without requiring six
mutations. A change in which copy matches, an error in assigning
alleles to copies or a shorter match could all produce the observation.

These sites precede the original reported Erfurt–Tell Masaikh segment.
The sixth Erfurt estimate has probability 0.96 and no qualifying read.
[Withholding the six](outputs/masked.tsv) leaves the opposite medieval
assignments at all 36 remaining markers. The input genotypes had already
been estimated with the six present. After the chromosome-wide 99%
filter both medieval people still favor opposite copies wherever their
own comparisons resolve, but the Tell Masaikh copy is unresolved
throughout that opening block.

## How well can we distinguish the histories?

The [registered tests](DESIGN.md) required recovery of at least 80%
of known shared examples and at most 5% positive calls in each relevant
alternative. The copy assignments passed the agreement rule in the
historical overlap but recovered only [71 of 120 clean insertions](outputs/recovery.tsv)
and 57 of 120 with added errors. A separate [toolkit review](outputs/phase_review.tsv)
of the overlap gave three indications of phase error and three
unresolved results across six comparisons. Phase describes which
alleles occur together on one copy.

The [original reads](outputs/read_summary.tsv) give no consistent
advantage to one common copy over the best alternative. In the right
piece the two [marker classes](outputs/right_summary.tsv) favor
different answers. The full rule also missed
[all 120 known shared examples](outputs/read_recovery.tsv) at the
observed depths. This negative result has little power to rule out
common descent.

A simple crossover calculation explains why a second period of shared
ancestry was worth testing. Suppose the older common ancestor lived in
600 CE. Among simulations with a Tàrrega–Tell Masaikh length close to
the observed value and both other matches at least 3 cM, a medieval
match at least 13.34 cM long occurred in **146 of 37,489** cases
(0.39%) if all three branches separated then. It occurred in **14,309
of 50,758** cases (28.2%) if the medieval pair shared a later ancestor
in 1050 CE. These are [conditional frequencies](outputs/timing.tsv)
under illustrative dates. They ignore where the matches begin and end.
No uninterrupted example can reproduce the original containment and
all three lengths within half a centimorgan. The [methods](METHODS.md)
explain why. Across all the tested dates, generation lengths and
sampling rules, the frequency of a 13.34 cM match or longer ranges
from 0 to 0.68% for a simultaneous split and from 20.5 to 46.7%
for a medieval ancestor in 1050 CE. Using the shorter exploratory
medieval length of 8.21 cM raises those ranges to 0.07–7.30% and
50.1–77.9%, respectively. That shorter interval leaves only the
0.345 cM overlap at its right end.

A shared stretch may have circulated before the lifetime of the person
buried at Tell Masaikh and persisted in medieval Jewish communities in
both Catalonia and Thuringia. A later shared ancestor of the two medieval
people remains possible. The decisive missing evidence is a reliable
assignment of the medieval copies across the gap, especially in Erfurt.
We retain the [earlier dating limits](../chr6_dating/README.md) and
make no inference about a migration route or a particular family.
