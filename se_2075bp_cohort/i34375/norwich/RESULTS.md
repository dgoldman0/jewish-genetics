# The Norwich chromosome match and its medieval connections

The man in the Akbari study and the person from Norwich share a stretch of
genetic material that helps distinguish the people buried at Tàrrega.
Where their match overlaps the earlier Erfurt comparison, the same Tàrrega
person fits both of them. We can identify the better match much more
confidently than we can trace a continuous chromosome copy. The wider
search leaves the history before Norwich open.

## Which Tàrrega match fits?

The [original comparison](../RESULTS.md) placed an 8.80 centimorgan (cM)
match between I34375 and Norwich SB676 on chromosome 4. The
[medieval study](../../../medieval_jewish_kinship/outputs/stage4e_multicarrier_hubs.tsv)
had already associated SB676 with Erfurt and Tàrrega here. Its
[comparison of opposite copies](../../../medieval_jewish_kinship/outputs/stage4e_junctions_breakpoints_audit.tsv)
identified a useful distinction. Erfurt I14903 could match both Tàrrega
individuals, ROQ2 and ROQ7, but they differed at 93 of 1,086 sites in
a way that precluded a single common copy across that interval.

The Norwich match overlaps the ROQ2 interval for 2.05 cM, from 11,285,331
to 13,153,756 bases. At [53 sites](outputs/distinguishing_sites.tsv),
ROQ2 and ROQ7 each carry two copies of opposing alleles and I14903
carries one of each. **At 51 sites the Norwich–I34375 comparison requires
the ROQ2 allele if the pair shared a copy.** Two sites remain unresolved.
All 11 [transversions](outputs/distinguishing.tsv) in this comparison
point to ROQ2. We examined these sites after seeing the pairwise results.
They explain the difference and reuse the same observations.

![Opposite homozygotes separate I34375 from ROQ7 in the overlap. The match with ROQ2 has no such conflicts there.](figures/copies.png)

Each tile covers 500,000 bases. A [conflict](outputs/pairwise.tsv)
means that both people have two copies of different alleles at the same
site with genotype probability at least 0.99. A tile crossing a boundary
can contain a conflict outside the highlighted overlap. Counts at right
use the exact boundaries. A gap of 641,478 bases between successive
markers near 9 million bases limits the precision of the left boundary.

## How far does the agreement extend?

All five people, including Erfurt I13861, could share an allele at each
of [436 jointly confident sites](outputs/joint.tsv) in the overlap.
The one modern profile that passed both original screens was compatible
at 44 sites available across the full group. The [copy comparisons](outputs/copy_tests.tsv)
favor the ROQ2 connection on the full overlap. Removing either of the
last two quarters changes the preferred arrangement on the imputed
transversions. The observed marker sets also disagree for I14903.
The data leave room for different chromosome copies to account for
adjacent matches.

The [flanking sites](outputs/flanks.tsv) show why the boundaries matter.
For I34375, SB676 and ROQ2 the uninterrupted stretch without conflicting
genotypes runs from 9,371,116 to 13,265,492 bases among the sites
available to all three. With I14903 it runs from 11,234,912 to
13,276,607. With I13861 it extends for 10.71 cM, but coverage is
lower and the observed and imputed models disagree. These are limits
of observed compatibility. They do not locate a recombination event.

## What can we reconstruct?

Of [2,321 sites](outputs/reconstruction.tsv) in the original Norwich
interval, the two ancient genotypes specify a candidate allele at 2,078
under the shared-copy assumption. The eight previously selected modern
profiles add 37 sites. At the remaining 206 the assignment stays open.
When we [omitted each modern profile in turn](outputs/leave_one_out.tsv),
none contradicted the resulting predictions. This check reuses a group
selected for compatibility.

After trimming five bases at each end, I34375’s [reads](outputs/read_checks.tsv)
contained the assigned allele at all 1,273 sites with at least eight reads.
At a minimum depth of five reads there was one discrepancy among 1,713
sites. These reads contributed to the original imputation. For I14903,
only [two sites](outputs/paired_reads.tsv) in the overlap reached eight
reads in both individuals.

## Earlier candidates

The [survey](outputs/survey.tsv) screened 23,734 additional historical
profiles. Of these, 21,994 had enough observations across the full
interval. We ranked people on alternating blocks and checked the
remaining blocks separately. Two of the [25 full-length nominations](outputs/candidates.tsv)
had positive scores on both sets and on the withheld transversions.

| Individual | Reported date | Discovery score | Withheld score | Withheld transversion score |
|---|---|---:|---:|---:|
| I42368, Akbari region SE | Mean about 150 CE | 28.51 | 19.07 | 3.14 |
| I19327, Noratus in Armenia | 370–197 BCE | 28.83 | 0.07 | 2.86 |

Scores are sums of log likelihood ratios. I42368 remained the leading
candidate when we removed the modern assignments. Much of the discovery
score comes from [one block](outputs/blocks.tsv), and the profile
lacks the one assessable rare allele predicted in the full interval.
I19327 had almost no support on the withheld blocks overall. Neither
reported date establishes a transmission route.

Four of [52 comparison copies](outputs/limits.tsv) produced an equally
strong or stronger result across the full interval. Across all five
search windows, 14 did so. **No outside candidate cleared the study
thresholds.** When we added a known full copy to each of 2,000
[simulated comparisons](outputs/detection.tsv), only 166 cleared the
complete rule. Thus the search had little power to exclude earlier
carriers. SB676, dated to 1150–1250 CE in the source roster, remains
the earliest well-supported participant in this particular comparison.
Its geographic origin remains unknown.
