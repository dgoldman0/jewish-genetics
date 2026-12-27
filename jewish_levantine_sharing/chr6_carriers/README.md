# Evidence for the chromosome 6 pattern in additional people

**One modern participant supplies a base at every site the first four
people left open.** In the public Bray Ashkenazi sample, B0047 has
two copies of the same allele at 1,039 of 1,040 called markers in
the original interval. At all 12 open sites that allele agrees with
the earlier estimate of the shared modern copy. At all six disputed
sites it agrees with the modern estimate and conflicts with the
Tell Masaikh genotype. The search of 13,706 historical people found
no earlier carrier reliable enough to change the [dating result](../chr6_dating/README.md).

## What B0047 adds

The [original reconstruction](../chr6_reconstruction/README.md) used
R3359.SG from Tell Masaikh in Syria (680–827 CE), ROQ4 from the July
1348 mass grave at Tàrrega and the modern participants B0418 and B0462.
If they shared one copy of chromosome 6, their genotypes fixed 257
bases at 269 jointly tested sites. At the other 12, all four people
carried both alleles.

A separate search window linking modern participants B0047 and B0168
to Erfurt overlaps the original interval from **100,448,757 to
106,369,045** in genome build GRCh37. All six people have compatible
genotypes at **251 of 251** jointly observed sites, including 85 on
the withheld marker set and 52 transversions across both sets.
Transversions are less sensitive to common ancient DNA damage.
At a historical genotype probability threshold of 99.9% instead of
99%, 223 sites remain and all are compatible. The
[six-person reconstruction](outputs/conditional.tsv) now specifies a
base at all 251 sites, conditional on one shared copy. These sites
include the 12 open positions. The DNA between markers remains unknown.

![Genotypes at the six disputed and twelve open sites. B0047 has two copies of the estimated modern allele in every column.](figures/alleles.png)

The [six disputed sites](outputs/disputed.tsv) lie just **outside**
the new pair's window. Across the full original interval, B0047
disagrees at exactly those six of 236 sites where the historical
pair specifies a base and B0047 has a call. After the last disagreement
B0047 allows all 223 remaining testable historical bases. The other
new person, B0168, conflicts with B0047 at nine markers, the last at
100,439,958. Interpreting B0168 as a carrier therefore depends on
where the comparison begins.

B0047 shows that the modern combination at the six sites exists in
directly typed DNA. Neither copy in B0047 could carry the imputed
Tell Masaikh alleles there. Together with the [original reads from
Tell Masaikh](../chr6_disagreements/README.md), this supports a real
difference at the left end. B0418 and B0462 each carry both alternatives
at all six positions. The data still allow a different assignment of
their local copies or a shorter overlap with Tell Masaikh.

### How much depends on the modern sample?

The [chip calls](outputs/flanking_calls.tsv) show one heterozygous
site in B0047 within the interval, compared with a median of 301
among the 467 participants. We found 521 heterozygous calls in the
9.19 million bases examined to the left and 183 in the 5.02 million
bases to the right. The cause of the local pattern is unknown.
[Three sites lack calls and one allows either allele](outputs/unfixed.tsv).
The [modern comparison sequence](outputs/modern_proxy.tsv) gives each
of the 1,039 observed homozygous bases and leaves those four sites
open. B0418 allows the allele in B0047 at [1,012 of 1,012 comparable
positions](outputs/b0047.tsv), and B0462 at 1,034 of 1,034. These
direct comparisons require no assignment of the original pair's copies.

Of the 446 people with complete calls at the 12 sites, 11 allow every
estimated modern base. [Only B0047](outputs/specific_bases.tsv) has
two copies of every one. Across the full interval [seven of 467](outputs/bray.tsv)
allow the estimated shared modern copy in all three original runs,
including the defining pair. One additional participant, B0430, also
allows every historical base at 234 tested sites. This is a selected
comparison within a single sample.

B0047 was in the background used to estimate the modern copies.
We repeated the phasing without B0047, then without seven selected
participants including B0047. [All 18 estimates stayed the same](outputs/refit_bases.tsv).
The two selected copies differed at one to three of 776 withheld
sites across the refits. Wherever those copies agreed and B0047
was homozygous, [all 1,005–1,007 comparable bases per run matched](outputs/refit_b0047.tsv).
The modern estimate thus survives the removal of B0047. The original
pair’s phase remains uncertain. Neither refit recovered any of the
150 simulated shared pairs under the complete rule. At ambiguous
sites where the procedure proposed a base, accuracy was 90.9% and
86.6%, below the 95% target.

## Can the match be extended?

The [phase review](outputs/phase_review.tsv) favored continuity in all
12 eligible comparisons that joined B0047 and B0168 with one of the
original modern people and one of the two historical people. These
reuse markers and participants. None tested the six people together.
The Erfurt sample I13865.AG provided too few observed transversions for
the same review. In the full window that first identified B0047 and B0168,
I13865.AG had two conflicts with the pair. Both sites lost qualifying
calls at the stricter genotype threshold. Neither lies within the
shorter Tell Masaikh–Erfurt overlap.

The second modern pair, B0258 and B0458, came from a window involving
ROQ4. They allow all 190 jointly tested bases fixed by the original
four people in their overlap. But at position 105,444,058 the original
four leave the base open, and the new pair have opposite homozygous
genotypes. Across the denser modern markers, B0258 excludes the
estimated copy at four sites from 105,412,932 to 105,536,491. B0458
excludes it at none. Even a favorable phase review with ROQ4 cannot
resolve those direct conflicts.

### What does the Erfurt overlap cover?

The [network search](outputs/network.tsv) found 28 measured pair
intervals between family groups on the merged network and two
qualifying survey comparisons. No three-way overlap passed the
network rule between distinct groups. The four distinct Erfurt pairs
from the main and exploratory networks each showed zero opposing
homozygotes internally. When we added Tell Masaikh and Tàrrega,
the four comparisons gave **30 to 151 conflicts** in their respective
intersections. [All four](outputs/compatibility.tsv) retain
conflicts on transversions at 99.9% probability.

I13865.AG remains the strongest historical comparison. The [survey and
exploratory calls](outputs/spans.tsv) place the right endpoint of
I13865.AG's match to ROQ4 at different positions. Intersecting each
with both other pair intervals gives the following bounds.

| Erfurt–Tàrrega call | Three-way intersection in base pairs | Genetic length on the historical map | Joint genotypes | Conflicts |
|---|---|---:|---:|---:|
| Survey | 102,609,098–106,350,725 | 3.888 cM | 942 | 0 |
| Exploratory network | 102,609,098–103,229,346 | 0.345 cM | 118 | 0 |

The lengths use centimorgans (cM), a unit of genetic distance. Across
the longer intersection, I13865.AG allows all 848 bases fixed by the historical
pair and all 120 fixed by the original four people that we could
check. Four historical genotype conflicts lie outside it. The nearest
ones at 102,466,397 and 106,358,865 fall away at the stricter threshold.
These observations leave the true endpoints uncertain.

## Did anyone earlier match?

The [historical search](outputs/coverage.tsv) compared the interval
after the six disagreements against the 41-panel collection. R3359.SG
was already in the collection and was excluded as a self-match.
ROQ4 was absent. We set aside four control profiles. With two different
sets of allele frequencies, 11,418 and 11,409 other people had enough
calls for the split test. Of these, 29 and 22 passed. Eighteen
passed with both reference groups and [eight also passed](outputs/candidates.tsv)
after removing the first 250,000 bases. The reported date ranges for
all eight end before 680 CE.

The same three profiles led both rankings, even after restricting
the search to the original marker grid.

| Profile | Reported date | What limited the inference |
|---|---|---|
| I13865.AG, Erfurt | 1250–1400 CE | First under both references. Too few informative transversions for a firm continuity result. The archive flags damage. |
| CGG_2_107508.SG, Haraldsted, Denmark | 1–200 CE | Only one of three subintervals had low mismatch under the first reference. The separate review favored background sharing. The archive lists a provisional result and a missing dating lab code. |
| I2143.AG, Ust’-Shamanka-1, Siberia | 2841–2494 BCE | Two of three subintervals had low mismatch. The all-marker result favored continuity, but transversions favored background sharing. The archive flags heterogeneity between the two dates. |

No candidate met the continuity requirement with both historical people.
That failure carries little exclusion power. The chromosome 4 positive
comparison also ranked first and failed continuity. In the
[simulations](outputs/calibration.tsv) the initial test recognized
29 of 32 full insertions and seven of 32 half insertions at high
coverage. Across all coverage groups **none of 96 full insertions**
passed the final test. The transversion requirement alone stopped every
case that reached that step. The screen can identify leads, but here
it cannot reliably distinguish an earlier carrier from someone sharing
only part of the pattern. Tell Masaikh remains the earliest dated
reference for the proposed connection.

See the [methods and reproduction notes](METHODS.md) for the
[initial design](DESIGN.md), [secondary checks](FOLLOWUP.md), source
reviews and the assumptions behind the comparisons.
