# I34375 and the families of medieval Erfurt and Norwich

The strongest evidence points to ancestry shared across medieval Jewish
communities. The man in the Akbari study had genetic matches among people
buried in Erfurt and those recovered from the Norwich well. The amount he
shared with each of them gives little reason to single out a family.
A stretch of genetic material he shared with a person from Norwich offers
the clearest lead for tracing that ancestry in living populations.

## The family comparisons

The [Akbari record](https://github.com/dgoldman0/adna-cross-site-kinship/blob/9e0a2e854baa138a42095259e7b50ec96aa81638/akbari_1240k/outputs/capture.tsv) gives I34375 the regional
label `SE` and a mean date equivalent to about 1554 CE. It supplies no
burial site or uncertainty interval. The [Jewish genetics study](https://github.com/dgoldman0/jewish-genetics/tree/fbeca6c5d0f42526ccec76ce11f03be67660f30d/se_2075bp_cohort)
selected him for his genetic affinity to people buried at Erfurt. We used
the genetic evidence to assess relationships and kept the reported dates
as context.

We tested [all 34 medieval people](outputs/people.tsv), including 24
from Erfurt, 3 from Norwich and 7 from Tàrrega. On observed genotypes,
[Genetic Kinship](outputs/validation_summary.tsv) favored the unrelated
model for 28 comparisons on both marker sets. Five favored a fourth-degree
relationship only with all markers, and one only with transversions, the
markers less susceptible to ancient DNA damage. No pair received the
same first- through fourth-degree assignment in both tests.

Both recorded Erfurt parent–child pairs, I13869 with I14904 and I14850
with I14853, ranked as first-degree relatives on both marker sets. That
result held after omitting each autosome in turn. Those controls establish
sensitivity to these close relationships. More distant kinship remains open.

Of the [33 previously reported segments](outputs/prior.tsv) at least
8 centimorgans (cM) long, 19 met the imputation quality requirement and
10 also passed both observed mismatch tests. The [design](DESIGN.md)
required a genotype probability of at least 0.99 at 70% or more of each
person’s sites and mismatch ratios of at most 0.78 on both marker sets.
The 10 intervals lie on six chromosomes and involve six people from
Erfurt and two from Norwich.
They survive keeping one person per recorded family and excluding
chromosome 22. Grouping three further pairs as possible relatives
leaves [eight intervals with six people](outputs/family_sensitivity.tsv).

Two Erfurt individuals, I13868 and I14903, each matched I34375 on
chromosomes 2 and 5. Their four intervals occupy distinct positions.
[Sequence reads](outputs/models.tsv) favored sharing at all four, with
both trimming rules and on transversions alone. An analysis that allowed
either chromosome copy to match [recovered](outputs/recovery.tsv) over
97% of each interval. These checks reuse the same specimens.

![Each of the eight matches falls below the 95th percentile of the amount that person shared with other medieval people.](figures/medieval_comparisons.png)

The figure shows the total length of segments of at least 8 cM for
each of the eight matches. The [unphased scan](outputs/diploid_pairs.tsv)
used the same model for all 595 pairs, including those between medieval
people. Its totals include segments outside the strict set. After quality
and family selection, 14 of 24 peers shared at least as much with I13868
as I34375 did. For I14903 the count was 9 of 23. None of the 25 retained
comparisons exceeded the 95th percentile for its [peer group](outputs/background.tsv),
even after removing chromosome 22 or the longest segment from each pair.
The same held for the full set of 34. These are descriptive thresholds. Differences in
age and coverage, the small groups and the original selection of I34375
limit what they can establish.

## A possible shared copy on chromosome 22

I34375’s longest reported matches involved I13870 (27.63 cM) and
I13867 (26.37 cM). I13870 had high-confidence genotypes at only 64.1%
of sites. He also had the highest [unphased total](outputs/rank.tsv)
with I34375 at 240.07 cM, yet 10 of 11 other people in his Erfurt
subgroup shared at least as much with him. I13867 exceeded both
mismatch cutoffs.

The three pairwise matches overlap for 20.68 cM. At each of
[4,043 high-confidence sites](outputs/phase.tsv) the three people could
have carried a common allele. When we tried [33 possible third people](outputs/substitutes.tsv)
alongside the Erfurt pair, the model favored a shared copy only for
I34375. His matches determined the interval in advance, so the comparison
is exploratory.

The [read model](outputs/models.tsv) also favored a shared copy. After
trimming five bases from each end, I34375 and I13867 had opposite
unanimous reads at [two sites](outputs/disagreements.tsv) among 1,557
with at least five reads each. With that coverage, the [model](outputs/depth_model.tsv)
expected about 3.4 such sites with a shared copy and 76.4 with independent
copies. Sampling one allele repeatedly can account for the discrepancies.

With the same trimming rule, the model favored a shared copy in all
100 [marker selections](outputs/spacing.tsv) using all marker types.
On transversions alone the count fell to 75, then to 33 when we also
removed the last quarter of the interval. Using allele frequencies from
the other medieval people’s observed calls reduced the count to 38 of
100 even for the full interval. [Observed single-allele calls](outputs/observed_copies.tsv)
also favored a competing arrangement on transversions. We cannot yet
tell which chromosome copies the three people shared.

## The Norwich segment in modern samples

We tested the ten strict intervals and the chromosome 22 overlap in
[1,488 modern profiles](outputs/modern.tsv). Each comparison required
at least 100 markers spanning 80% of the interval. The ancient and
modern genotypes had to allow a common allele at every tested site,
and the model had to favor one shared copy on spaced markers. The
Behar and Bray panels identified the following leads before we tested
the [Gladstein–Hammer panel](SECONDARY.md).

| Ancient match with I34375 | Behar | Bray | Gladstein–Hammer | Modern sites with conflicting alleles |
|---|---:|---:|---:|---:|
| Norwich SB676, chromosome 4, 8.80 cM | 1 of 27 | 3 of 467 | 4 of 272 | 0 of 513 |
| Erfurt I14903, chromosome 5, 9.48 cM | 2 of 27 | 5 of 467 | 1 of 272 | 8 of 951 |

The denominators cover the Ashkenazi groups, including the combined
Ashkenazi and French Jewish group in Behar. Across the full survey,
[22 qualifying profiles](outputs/modern_candidates.tsv) came from those
groups. [Comparisons outside chromosomes 4 and 5](outputs/candidate_overlap.tsv)
flagged no repeats among them. No profile qualified across the whole
chromosome 22 overlap. None of the 19 Sephardic profiles qualified.
That sample is too small to assess how widespread the segments are.

The last column compares the eight modern profiles for each interval
[with one another](outputs/modern_joint.tsv) wherever at least two had
calls. Only 56 markers were available in all eight Norwich matches.
At 48 sites where both ancient people carried two different alleles,
the modern profiles still agreed on a possible shared allele. These
sites are informative because the ancient genotypes allow either allele.
When we [included less certain ancient genotypes](outputs/array_sensitivity.tsv),
lowering the probability threshold from 0.99 to 0.90, all eight Norwich
matches and four Erfurt matches remained free of conflicts.

At some sites the modern profiles allow only one shared allele. For
Norwich, I34375’s [trimmed reads](outputs/modern_reads.tsv) contained
that allele at all 268 such sites with at least eight reads, including
59 transversions. The equivalent count for Erfurt was 364 of 365.
These reads contributed to the imputation that helped select the
matches. The Norwich interval also overlaps
[an earlier Erfurt and Tàrrega match](outputs/norwich_overlap.tsv) for
just 2.05 cM. That short overlap and the gaps in joint marker coverage
leave open whether the same chromosome copy runs throughout. These
comparisons establish neither direct descent nor religious identity.

The [chromosome 4 follow-up](norwich/RESULTS.md) compares the two
Tàrrega matches to the same person buried at Erfurt. At 51 informative
sites the Norwich and Akbari genotypes together specify the allele
carried by ROQ2. The wider search found no earlier example that met
the full criteria, which recovered relatively few simulated carriers.
