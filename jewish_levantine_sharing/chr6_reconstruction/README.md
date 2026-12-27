# A possible chromosome 6 haplotype shared across Tell Masaikh, Tàrrega and a modern Ashkenazi sample

**If the four people shared one unchanged chromosome copy, their genotypes
specify its base at 257 of 269 tested positions.** At the other 12, all
four people carry both alternatives. The [sequence table](outputs/sequence.tsv)
gives one row per position. Read `conditional_base` for the reconstruction.
A dot means the base remains open. The statistical estimate for the modern
pair appears separately in `modern_phase`.

The [original comparison](../README.md) spans 100,289,626–106,369,045
base pairs on chromosome 6 in reference build GRCh37, a genetic distance
of 5.993 centimorgans. R3359 was buried at Tell Masaikh in Syria in
680–827 CE and ROQ4 in the July 1348 mass grave in Tàrrega. B0418 and
B0462 are participants in the public Bray Ashkenazi sample.
Consecutive markers in the four-person comparison lie up to 217,124 base
pairs apart. The reconstruction leaves the intervening DNA unspecified.

## What the four genotypes determine

At a marker where someone carries two identical alleles, any shared copy
must carry that allele. We found no site where one person's genotype
rules out the only allele another could share. The two historical
genotypes are estimates made with a reference panel. We required a
genotype probability of at least 99% in each historical person.

| Who determines the base? | Original markers | Additional markers | Total |
|---|---:|---:|---:|
| Each pair gives the same answer on its own | 131 | 65 | 196 |
| Only the historical pair | 18 | 17 | 35 |
| Only the modern pair | 19 | 7 | 26 |
| Either base remains possible | 9 | 3 | 12 |
| All four genotypes available | 177 | 92 | 269 |

Among 56 transversions, which are less susceptible to characteristic
ancient DNA damage, the genotypes fix 53 bases. Raising the historical
probability threshold to 99.9% retains 238 jointly tested sites and
[fixes 228 bases](outputs/summary.tsv). The original 2M table has a
single-allele observation from both burials at 71 of the 257 fixed sites.
Both observations
match the proposed base at 51, one matches at 18, and neither matches at
two. Each observation can come from either chromosome copy.

## Why the first part of the interval matters

We estimated the two modern people's chromosome copies separately using
Beagle. In each of three runs, one pair of copies agreed at all 200
original markers typed in both people. Holding those choices fixed, the
copies agreed at **775, 774 and 775 of 776 additional markers**.
[Changing either copy](outputs/orientations.tsv) produced 211–222
differences on those markers.

The 35 sites where only a historical homozygote determines the base give
a sharper test. The modern genotypes allow either base there, and the
phasing program saw no historical data. Its estimated shared base agreed
at **29 of 35**. The six disagreements all lie between positions
100,292,363 and 100,403,514. All six involve R3359. The original 2M
table has an observation from R3359 at one. The [original sequencing
reads](../chr6_disagreements/outputs/six.tsv) cover four, including a
transversion. All four support the estimated Tell Masaikh base after
strict trimming. Five of the six estimates persist at 99.9% genotype
probability.

![Locations of the 269 markers and the six divergent base estimates](figures/marker_evidence.png)

Beyond the first 250,000 base pairs the modern estimate agrees with
all 239 fixed bases, including the remaining 29 historical tests. We
[examined that split](CHECKS.md) after seeing the positions. A shorter
shared segment, a local error in assigning the modern copies and errors
in the historical genotypes remain possible. The data do not locate a
breakpoint. We retain the full interval and all six disagreements.

The [comparison of explanations](../chr6_disagreements/README.md) found
that both modern people have identical genotypes at the first 30 tested
markers. Using both other chromosome copies there resolves all six
disagreements. Changing only one introduces 13 modern differences.
An alternative in which Tell Masaikh joins the match later fits the 256
jointly tested sites beyond the last disagreement. The link between the
local copies and the remainder of the interval remains uncertain.

Across all available sites, even when the other historical person lacks
a call, [ROQ4 could carry the modern estimate at 301 of 301 positions](outputs/historical_checks.tsv).
R3359 could carry it at 272 of 278. The contrast is consistent with a
longer match to ROQ4. Neither count establishes which copy carried the
alleles.

## What remains unresolved

The three runs agreed on a modern base at all 12 open sites. The
[simulation checks](outputs/controls.tsv) explain why these estimates
remain provisional. Of 150 simulated pairs with a known shared copy,
the test recovered none on chromosome 6 and two on chromosome 4.
At sites where both simulated people carried both alleles and the
procedure proposed a base, it was correct at 3,466 of 3,859 sites on
chromosome 6 (89.8%) and
5,193 of 5,883 sites on chromosome 4 (88.3%). Both fell short of the
[registered 95% requirement](DESIGN.md). With the true copy labels
supplied, [the same counting procedure](outputs/known_phase.tsv)
recovered every shared pair and rejected every rotated pair.

The observed chromosome 4 Norwich–Tàrrega comparison and the chromosome 6
pair both passed the modern agreement rule. In the [toolkit review](outputs/phase_review.tsv)
with one modern participant phased, the other unphased and one historical
person represented by observed alleles, continuity was the preferred
explanation in all 12 chromosome 6 evaluations. These are repeated tests
of two separate trios. They share samples and markers, and a ranking of
explanations for each trio cannot establish that all four people share
a single uninterrupted copy.

### Does Erfurt help choose between the remaining bases?

An earlier [Erfurt comparison](../../historical_network/22_levant_medieval_jewish_geva/outputs/stage1_cluster_carriers.tsv)
places I13865 within a shorter 3.888-centimorgan overlap from
102,609,098 to 106,350,725. The person's genotype allows the reconstructed
base at all 120 testable four-person sites there and all 848 testable
positions fixed by the historical pair, including 156 transversions.
Across the full interval the historical pair gives four conflicts, all
outside the overlap. Of the nine unresolved sites inside it, I13865
carries both alternatives at six and lacks a qualifying call at three.
The Erfurt sample carries a damage warning.

Two [other comparisons](outputs/comparators.tsv) conflict with the
four-person reconstruction. Bray participant B0324 has three conflicts
in 255 calls and Bulgarian Sephardic participant A0072 has ten in 51.
None of these additional people contributed to choosing a base.

## Files

* The [269-marker sequence](outputs/sequence.tsv) is the primary result.
  The [wider marker table](outputs/haplotype.tsv) also gives the historical
  pair's 1,592 fixed bases and the modern pair's 853. They overlap at
  196 sites. The resulting 2,249 distinct positions have different levels
  of coverage. Only 257 have a fixed base and genotypes in all four people.
* The [methods and reproduction instructions](METHODS.md) describe the
  public samples, controls, phase tests, table columns and export to a
  haploid variant call format (VCF) file. The export leaves the 12 open
  positions missing. Run `python3 -B verify.py` to check the compact
  evidence without the genotype files.
