# Can the Tell el-Hesi matches tell us which way people moved?

**The clearest connection is within the Levant.** On chromosome 1, the
better-covered sister from Tell el-Hesi in the southern Levant (I11095)
shows unusually close agreement with a person buried at Tell Masaikh in
Syria (R3361, 1176–1264 CE). The same region also resembles DNA from a
medieval Erfurt burial (I14741). The evidence does not establish that all
three people carried the same inherited copy.

An old stretch of DNA can travel long after its common ancestor lived. We
therefore looked for something that might distinguish the later history of
one branch. If a family carried an old stretch and a distinctive piece of
adjoining DNA, we could look for that combination among earlier burials
on either side of the Mediterranean. **None of the three regions yielded
a reliable combination across a boundary.** Older shared ancestry remains
plausible. We cannot distinguish it from movement towards Europe before
the medieval burials or movement back into the Levant before the sisters
lived. We recommend keeping these observations outside the global network.

## Which connections held up?

The [original search](../22_levant_medieval_jewish_geva/README.md) involved
reconstructed genomes. We went back to the sequence reads at positions
outside all the original marker sets. The table reports the expected
mismatch between one read from each person, averaged over positions
covered in both. Each row compares the selected interval with 12 nearby
intervals of the same physical length. Lower mismatch indicates closer
agreement. The [registered test](DESIGN.md) also checks allele frequencies,
damage, trimming and sample identity.

| Tell el-Hesi compared with | Interval | Sites read in both people | Mismatch | Nearby median | Assessment |
|---|---|---:|---:|---:|---|
| Erfurt I14741 | 1q, original overlap | 139 | 10.2% | 17.4% | Primary screen passes. Strict identity check falls short. |
| Erfurt I14741 | 1q, wider interval | 174 | 9.9% | 17.2% | Same observation under wider boundaries. |
| Tell Masaikh R3361 | 1q, original overlap | 253 | 12.6% | 16.7% | Passes read and identity checks. |
| Erfurt I14741 | 2p | 80 | 23.2% | 18.3% | Evidence weighs against one shared copy. |
| Tàrrega ROQ4 | 2q, full interval | 531 | 11.7% | 18.5% | Sensitive to marker type and reference group. |
| Tàrrega ROQ4 | 2q, shorter overlap | 363 | 11.2% | 18.2% | Same limitation inside the overlap. |
| Erfurt I13863 | 2q, shorter overlap | 238 | 12.8% | 19.4% | Strongest result on the original markers. The read check is mixed. |

![Mismatch at the selected and nearby regions, including direct checks between the other burials](figures/read_comparison.png)

**Chromosome 1, long arm (1q).** The Tell Masaikh comparison holds up at
80 transversions, which are less vulnerable to the main patterns of ancient
DNA damage. Mismatch falls to 8.2% against a nearby median of 17.2%.
The [Erfurt replay](outputs/mask_replay.tsv) reproduces the earlier result
at 149 positions and retains support after excluding ten more sites from
the full ancient marker panel. The [identity check](outputs/identity.tsv)
for I14741 passes at 108 of 109 positions under standard trimming. Only 78
of 79 agree after trimming seven bases from each end, below both the
100-position and 99% requirements. We therefore retain the Erfurt
comparison as a lead.

There is a second obstacle to putting these three people on one branch.
The direct Tell Masaikh–Erfurt comparison fails on the original interval.
On the [exact intersection of their two Erfurt matches](outputs/read_boundaries.tsv)
(243,686,913–245,022,553 bases), all three pairs favor sharing when we use
all substitutions. The Tell Masaikh–Erfurt comparison reverses on
transversions in both reference groups. Two matches to the sisters'
family could involve different copies or a common local pattern. The
earlier Syrian burial cannot establish where the family's DNA originated.

**Chromosome 2, short arm (2p).** The proposed second match to I14741
has more disagreements than the nearby median. The 96 qualifying
identity positions agree but fall short of the minimum. A match on two
chromosomes was also fairly common in the [original screen](outputs/recurrence.tsv).
Six of 27 better-covered medieval people matched I11095 on two chromosomes
at 150 markers per centimorgan, a unit of genetic length. At 220 markers
per centimorgan only I14736 did, on chromosomes 4 and 17.

**Chromosome 2, long arm (2q).** The 4.353-centimorgan overlap with Erfurt
I13863 lies inside the 7.563-centimorgan Tàrrega match. Only I13863 and
I11095 pass the original-marker test across both reference groups and
both substitution classes, including all the transversion tests omitting
one quarter at a time. The sequence reads outside those markers give
weaker evidence. With European frequencies the score for one shared copy
falls from +3.17 across 238 sites to −0.19 across 50 transversions. The
worldwide transversion score is +0.85. The sign also depends on the
reference group for Tàrrega. The direct Tàrrega–Erfurt check fails.
[Full scores and decisions](outputs/pair_summary.tsv) keep these overlapping
comparisons separate.

## What the adjoining DNA added

The apparent extension lay just beyond the shorter 2q overlap. All three
pairs showed a rare T at the [same position](outputs/shared_sites.tsv),
239,729,732. Tell el-Hesi had two T reads out of 12, Tàrrega one out of 12,
and Erfurt I13863 one out of one. This C-to-T change is susceptible to
ancient DNA damage. Only one read covers it in Erfurt, so its presence on
a particular inherited copy is uncertain.

[Removing this position](outputs/site_sensitivity.tsv) changes the standard
Tell el-Hesi–I13863 score on the adjoining stretch from +1.27 to −1.06
with European frequencies and from +1.68 to −0.22 with worldwide
frequencies. The central comparison barely changes when we omit the
other rare site within it, at position 238,361,101. The two rare alleles occur together on
[5 of 5,008 modern reference copies](outputs/modern_tags.tsv), including
zero of 1,006 European copies. These counts do not establish ancient phase.
Neither rare change is a transversion.

We checked 33 possible third people for each of nine overlapping pair
comparisons, including four earlier Lebanese and Syrian burials, medieval
Sidon and the other sister. [No comparison](outputs/extensions.tsv)
sustained the same copy across the interval and either adjacent two
centimorgans with a compatible rare transversion on both sides. The
opportunities were sparse. For I11095 and I13863, for example, there were
only six jointly readable rare transversion sites outside the panel in
the central interval. Failure to find such a marker leaves the direction open.

## What changed on review of the preceding study?

The [Sidon and three-person study](../23_sidon_and_levant_trios/README.md)
still supplies no secure route. All three dense Sidon matches of at least
six centimorgans occurred among seven lower-coverage medieval profiles and
[none among the other 27](../23_sidon_and_levant_trios/outputs/stage3d_si45_highcov_rates.tsv).
The Sidon lane matched the expected person best, but [raw transversion agreement](../23_sidon_and_levant_trios/outputs/stage3_si45_qc.json)
was 93.13% against a 99% target. The 99.95% result concerns high-confidence
reconstructed homozygotes, a different comparison. The [European control](../23_sidon_and_levant_trios/outputs/stage3b_si45_stratum_rates.tsv)
averaged 1.328 centimorgans per pair against an expectation of at most one.
On chromosome 9, the [final classifications](../23_sidon_and_levant_trios/outputs/stage3d_si45_chr9_phase_review.tsv)
were two background calls and four unresolved. We treat Sidon as a
sensitivity check.

The earlier chromosome 4 positive control extended beyond the documented
three-person overlap. Its wider interval contains 117 incompatible
high-confidence sites. Returning to the [original overlap](../14_norwich_network/outputs/norwich_loci_triples.tsv)
leaves zero conflicts among 2,602 sites, and all four full raw comparisons
favor one copy, up from one of four. The narrower result becomes unstable
when we omit quarters, and we examined it after seeing the initial result.
The [boundary diagnostic](outputs/control_bounds.tsv) explains the discrepancy
without changing the registered decision to withhold three-person conclusions.

## What could distinguish the histories?

An earlier Levantine branch carrying a distinctive combination also found
in later European families would strengthen the case for movement towards
Europe. The reverse sequence, especially a combination already present in
unrelated European Jewish families and then appearing in several southern
Levantine families, would strengthen the case for movement back. Either
interpretation needs well-sampled local comparisons through time, including
other communities, to show a change in distribution. The two sisters give
us one late family. Their [burial context and dates](METHODS.md) cannot
supply that comparison or establish religious affiliation.

See the [study design](DESIGN.md), [additional diagnostics](DIAGNOSTICS.md),
[two-site sensitivity check](TAG_CHECK.md), [methods and reproduction instructions](METHODS.md)
and [input checksums](outputs/inputs.tsv). No network entries were added or changed.
