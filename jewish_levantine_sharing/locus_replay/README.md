# Can a pair of medieval people lead us to a third?

**Yes, for a shortlist.** A search starting from two people placed a
previously recorded third person among the first three candidates in
six of seven comparisons. Searching shorter windows recovered the
seventh. Simply counting matching alleles also recovered six at each
scale. The strongest reason to use the tools together is that they
let us examine *which part* of a match a third person could share.

## What happened at the ends?

We tested pairs from Erfurt, Norwich and Tàrrega on chromosomes other
than 4 and 6. In seven cases a separate, more permissive network
recorded a third person with a segment matching each member of the
pair. The intersection of the three reported segments gives a
comparison interval. We kept it out of the ranking and used it only
after selecting the short windows.

At a marker where one member of the pair has two identical alleles,
the pair can specify a base for a possible shared copy. If the third
person has two copies of the opposite allele, all three genotypes
cannot fit one unchanged copy at that marker. The [site counts](outputs/compatibility.tsv)
cover the part of each selected window where the pair specified a
base and all three imputed genotypes reached 99% probability.

| Chromosome | Third person | Conflicts / tests within the three-way intersection | Conflicts / tests beyond it | End with conflicts |
|---|---|---:|---:|---|
| 3 | I14852.AG.TW | 0 / 2,148 | 5 / 105 | Left |
| 5 | I13867.AG | 0 / 1,832 | 2 / 159 | Right |
| 9 | SB605.SG | 0 / 1,032 | 12 / 66 | Right |
| 10 | I13865.AG | 0 / 692 | 0 / 14 | Neither |
| 10 | I13865.AG | 0 / 1,272 | 2 / 33 | Right |
| 10 | I13867.AG | 0 / 1,072 | 2 / 48 | Right |
| 15 | SB676.SG | 0 / 1,344 | 15 / 75 | Right |
| **Total** | | **0 / 9,392** | **38 / 500** | |

The [first and last conflicts](outputs/boundaries.tsv) lie on one side
in each of the six comparisons with any conflicts. At 99.9% probability
we found 0 conflicts in 8,327 tests inside and 30 in 429 outside.
Restricting the 99% analysis to transversions, which are less sensitive
to ancient DNA damage, gave 0 in 1,869 inside and 2 in 95 outside.
The totals count marker comparisons, including reused positions.
The network and this check use the same imputed genomes. Agreement
within a reported segment is therefore partly a consequence of how
the segment was identified. The comparison of conflict locations
with reported endpoints was exploratory.

For [chromosome 6](../chr6_carriers/README.md) this gives a reason
to test whether the Syrian person shares a shorter interval with the
modern participants. The replay has no independent measurement of the
Syrian endpoint. In particular, the last disagreement at position
100,403,514 only marks the last observed incompatibility with B0047.

## What did the search contribute?

The [design](DESIGN.md) preceded scoring. We had already inspected the
two inventories. The main network supplied [156 pair intervals](outputs/seeds.tsv)
across 20 chromosomes. In each case we excluded the pair and anyone
in their family groups. The exploratory network supplied seven
[comparisons](outputs/comparisons.tsv) involving six starting intervals,
five target people and five chromosomes. Two targets share a starting
interval on chromosome 10. None of the seven had a measured link to
either member overlapping the starting interval in the main inventory.
Each had 27 eligible candidates.

| Retrieval rule | Whole pair interval | Best eight-centimorgan window per person |
|---|---:|---:|
| First three with both frequency references | 6 / 7 | 7 / 7 |
| First three by fraction of matching alleles | 6 / 7 | 6 / 7 |
| Passed the scanner's two halves with both references | 5 / 7 | 6 / 7 |
| Passed its continuity check with both references | 0 / 7 | 1 / 7 |

Three names drawn uniformly from the eligible pool would recover
0.78 of the seven on average. Restricting each draw to the target's
own cemetery gives 2.78, including two Norwich comparisons where that
rule picks everyone eligible at the site. A separate [check after
ranking](FOLLOWUP.md) kept the shortlists fixed and exchanged target
names within cemeteries. We kept repeated names together and required
distinct, eligible replacements. Of [22,176 assignments](outputs/relabel.tsv),
four recovered at least six whole-interval targets and one recovered
all seven in short windows. The actual names are included. Coverage,
kinship and previous selection differ between people. These counts
describe the rankings and cannot supply a probability of shared descent.

The scanner's continuity check uses both members of the pair, local
mismatch rates and transversion evidence. The [chromosome 5 window](outputs/review.tsv)
from 56,334,239 to 66,716,457 on GRCh37 was the one recorded comparison
to pass. It connected SB604.SG and SB676.SG from Norwich with I13867.AG
from Erfurt. Both conflicts fell beyond the recorded three-way end at
66,144,813. Two Bray pairs also had overlapping modern entries for all
three people. Both pairs include B0159. The [earlier continuity audit](../../historical_network/18_sb604_19panel_modern_snowball/outputs/stage3d_candidate_continuity_audit.tsv)
already distinguished I13867.AG from I14903.AG in this region using
a different starting pair. This is a useful example for testing the
workflow. It supplies no independent discovery.

Across all 156 intervals, the shorter search returned 415 person and
interval combinations in both top threes. Of these, 90 had a
[modern pair entry](outputs/modern_links.tsv) for the candidate
overlapping both selected windows. Eleven passed continuity on the
same window with both references. The only one of those eleven with
neither candidate link in either measured inventory involved SB676.SG
and the chromosome 14 pair I14897.AG.TW and SB605.SG. At 99.9%
probability eight conflicts remained, including four transversions.
We cannot infer a shared copy across that whole window. The other
nominations without recorded comparisons have unknown status.

## What B0047 added on chromosome 6

Of 2,258 retained modern entries, 16 overlapped the shorter chromosome 6
region. [Nine Bray entries](outputs/original_links.tsv) involved 17
people. The two involving Erfurt participant I13865.AG or Tàrrega
participant ROQ4 were both in the [earlier modern screen](../../modern_placement/08_single_seed/outputs/entries.tsv).
The historical scanner ranked I13865.AG first. Following that person's
modern matches led to B0047 and B0168.

At 159 markers B0418 and B0462 each carried both alleles. Their estimated
shared copy specified a base at 158. B0047 had two copies of that base
at [all 158](outputs/modern_check.tsv), including 34 transversions.
The markers are linked, the comparison was selected, and B0047 was
in the original phasing panel. The [refits](../chr6_carriers/README.md#how-much-depends-on-the-modern-sample)
address the influence of that participant. The frequency of finding
another equally informative modern person remains unknown.

## Reproduction

Use the [public inputs and SHA-256 digests](outputs/inputs.tsv), the
[parent study's public calls](../METHODS.md) and the [two frequency
lists](../chr6_carriers/METHODS.md). The [29 people](outputs/samples.tsv)
represent 27 family groups. Dates, library types and archive warnings
are retained. The Norwich observations use the damage-masked calls.
For three Erfurt people the historical file uses a capture identifier
for the imputed sample and links to the shotgun observations. All
coordinates use GRCh37.

1. Run `python3 -B inventory.py` with the catalogue and toolkit as
   sibling checkouts. It uses the library behind `genetic-network-loci`
   on the main Jewish network with distinct families and a minimum
   four-centimorgan intersection. Only the resulting seeds, samples
   and input register are needed on the compute host.
2. On GEEKOM run `screen.py` then `rank.py` with the study Python
   environment and one numerical thread. The unmodified experimental
   `scan_consensus.py` at toolkit revision `34c6adaa` scanned 156 full
   intervals and 682 eight-centimorgan windows with four-centimorgan
   steps and an additional right-aligned window where needed. The two
   scans took 39 and 54 seconds. There were 384 and 1,062 people in
   the two disjoint frequency sets. We used observed single alleles
   for targets and a 99% minimum diploid probability for the pair.
   Every packed call was checked after alignment.
3. Use the [saved ranks](outputs/ranks.tsv) for `assess.py`, then run
   `review.py` locally. Ranking requires 50 sites including ten
   transversions. We used the reported full score, breaking ties by
   transversion score then sample identifier. The simple count uses
   all forced markers before frequency filtering in eligible windows.
   Only two of 4,188 candidate comparisons lacked any eligible short
   window. Both were outside the seven recorded comparisons.
4. Send the selected windows in `outputs/review.tsv` to GEEKOM for
   `check_calls.py`. Return the compact compatibility counts and run
   `summarize.py` locally. Run `python3 -B verify.py` to check the saved
   tables and available source hashes without the genotype archives.
