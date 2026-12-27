# Can we tell which way the Tell el-Hesi connections ran?

**Registered 27 December 2026.** This follow-up in historical network discovery tests what
a proposed connection between named burials can tell us before any change to a
network. The [Ottoman Palestine survey](../../eastern_mediterranean/01_ottoman_palestine/README.md)
identified one family. The [Levantine search](../22_levant_medieval_jewish_geva/README.md)
and [Sidon and three-person comparison](../23_sidon_and_levant_trios/README.md) selected
the intervals. Their results, including raw chromosome 1 support, the comparison with
Norwich, rarity estimates, earlier age estimates and overlapping Sidon calls, were
known at registration (baseline `eacba84`). All follow-up tests condition on that
selection. The chromosome 2 reads outside the discovery markers and the flanking
comparisons have yet to be scored.

## Rival explanations

A. Older shared ancestry predicts a core compatible with multiple backgrounds.
The sampled copies need not share their later flanks. A local excess of agreement
can also arise through common linked variants, genotype reconstruction or sparse
coverage. Weak evidence leaves these alternatives open.

B. Recent movement from the Levant into Europe could carry a particular combination
of alleles across the core and a flank from an earlier Levantine branch to a medieval
Jewish community. Transmission must predate the relevant European burial.

C. Movement from Europe into the Levant could bring an older core back with a new
flank. The strongest clue would be a distinctive combination already found in
separate medieval Jewish families in Europe and carried by the later Tell el-Hesi family.
Either route could include intermediate populations. An older Levantine core and a
later return are compatible. Neither an allele's age nor the oldest observed burial
locates the common ancestor or dates the journey.

## Fixed comparisons

Use GRCh37, inclusive base coordinates. The eastern endpoint in each row is the
better-covered sister I11095.AG. The genetic lengths are previous pairwise calls.

| Window | Chromosome | Start | End | Western comparison | Previous length |
|---|---:|---:|---:|---|---:|
| 1q | 1 | 244266817 | 245490691 | Erfurt I14741.AG.TW, original three-person window | 4.048 cM overlap |
| 2p | 2 | 7646362 | 9324811 | Erfurt I14741.AG.TW | 4.149 cM |
| 2q | 2 | 236209397 | 240114137 | Tàrrega ROQ4 | 7.563 cM |
| 2q_core | 2 | 236979552 | 239463148 | Erfurt I13863.AG.TW and, separately, ROQ4 | 4.353 cM overlap |

Treat the last two rows as one region. Test the two western partners directly on
the overlap. Revisit the Syrian comparison R3361.SG with both endpoints at 1q.
Use the original 5.463 cM interval (243686913–245647361) as a boundary check.
Neighbouring tests and related people supply no independent replication. Count
how often Study 22 reported at least two distinct chromosomes for the same person
against the 27 nonreplicate medieval Jewish genomes with at least 70% of calls at
genotype probability 0.99. Repeat with 220 markers per centimorgan (cM) in place
of 150. Use all eligible people as denominators, including zero-hit people.
These are descriptive comparisons of selected matches.

## Independent sequence positions

Use the archived public runs for I11095, I14741, I13863, ROQ4 (whole-genome library
alone to avoid capture targeting), and R3361. Verify sizes, MD5 and SHA-256, build
and polarity. Preserve compact regional counts and provenance before releasing
temporary downloads. Keep the earlier raw calls for the other sister I11094 as
a family check only. Require primary nonduplicate reads, mapping quality at least
30 and base quality at least 20, trimming two bases at each end (seven for ROQ4).
Repeat with seven for everyone. Check at least 100 outside-target transversions
with three or more concordant reads against the public calls, seeking at least
99% concordance. Below that level flag the person and withhold positive conclusions.

Reuse the Study 23 read-count and likelihood routines unchanged on biallelic
1000 Genomes sites outside the union of the 2M, 1240k and discovery grids.
Follow the implemented minor-allele frequency cut of 1% in either the European
or worldwide panel. Compare the two panels separately and repeat on
transversions, which avoid the principal ancient damage substitutions. Hold
the error probability at 0.002, seed at 2301 and 4,096 depth-matched simulations.
Use 12 disjoint equal-width comparison windows, stepping away from the nearer
chromosome end towards the interior, starting 2 Mb beyond the target. Exclude
any other target and report actual counts. Report ranks with the target included.

Call a pair locally supported only with a positive all-site log likelihood
ratio for one shared copy versus none and simulated background tail below 0.05
in both panels, nonnegative transversion ratios in both, lower mismatch than the
control median, positive strict-trim European all-site ratio and passing identity.
Show power and strict transversions even on failure. Distinguish the nominal
simulation tails from empirical ranks. Simulations omit linkage and the original
search. Neither yields a calibrated probability of kinship. Require every pair
for a proposed trio. No automatic admissions, including after a pass.

## A second observation on the same inherited stretch

Use the Genetic Kinship `copies.compare` implementation on observed single alleles
in each fixed interval and the immediately adjoining 2 cM on each side, on the
same marker map as the original calls. Test each pair and each pair with a third
person. Compare a single copy shared by all three against the best alternative
including two opposite copies. Keep transitions and transversions separate, use
European and worldwide 1000 Genomes counts, and repeat omitting each quarter.
Use exact coordinate and allele matches, admitting explicit swaps. Report gaps,
missing markers and full assignment differences. Exclude imputed calls from this
comparison. Use the Study 23 positive and opposite-copy controls on chromosome 4
(25–34.883 and 27.042–33 cM). Treat controls as diagnostics. If they fail to
separate, withhold three-person conclusions. A candidate extension requires at
least 20 jointly observed transversions, a positive common-copy margin for both
marker classes and both backgrounds, maintained when each quarter is omitted
from the transversions, on the core and the same flank. These are conservative
robustness checks with no claim of calibrated significance.

Test four older eastern burials (R12229, R3473, R3359 and syr013), medieval
R3361 and SI-45 separately, and the three cleaned Norwich profiles plus the
other eligible Erfurt and Tàrrega comparators. Keep the other twin separate
and exclude the focal people from their own comparisons. Retain the Sidon
lane as sensitivity given the original raw concordance and European control
targets. Document dates, assay and damage warnings. Show any disagreement
between chronology or quality records. Do not treat different cemeteries as
independent pedigrees without a kinship check.

As a proxy for a distinctive inherited combination, count jointly observed
minor alleles (worldwide frequency 1–5%) in the two endpoints and each third
person on the same marker grid. Tabulate both numerator and callable opportunities,
including transversions. Also check rare agreement outside the discovery grid
in the two endpoints. Raw observations alone cannot phase rare alleles.
Check the provisional imputed chromosome copies at the fixed windows, including
which of the four copy pairings has the fewest mismatches in each window and
whether rare markers are compatible on those copies. Require a unique consistent
copy pairing, plus at least one jointly observed rare transversion on either
side of a proposed core-to-flank connection. Ambiguity, opposite-copy solutions
and discordant marker classes prevent attribution. A matching flank would still
require a replicated dated branch with earlier unrelated carriers, appropriate
local and non-Jewish comparators, and evidence for a change in geographic
distribution. A single late family cannot establish population movement.
Report directional evidence separately for each region, including an explicit
undetermined outcome. Do not infer Jewish identity, conversion or a migration
route from a shared interval. No changes to the portable network.
