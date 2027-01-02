# Which chromosome copy connects I34375 to Norwich?

The earlier Jewish genetics study already included Norwich SB676 in a
comparison with Erfurt and Tàrrega. The new question is whether the
stretch shared with I34375 continues through that group and whether
other historical people preserve it. A match on part of the chromosome
could reflect a shorter stretch, sharing on opposite copies or common
local variation.

## Fixed historical and modern comparisons

Freeze the [original Norwich interval](../outputs/windows.tsv) on
chromosome 4 at GRCh37 positions 7,682,895–13,153,756 inclusive. Use
the [medieval study](https://github.com/dgoldman0/jewish-genetics/tree/fbeca6c5d0f42526ccec76ce11f03be67660f30d/medieval_jewish_kinship)
interval of 11,285,331–15,958,951 for the second comparison. Its
principal members are I14903, ROQ2 and I13861. Compare the intersection,
the portions to either side, both full intervals and their union.
Keep each original boundary. Look at adjacent flanks for changes
in compatibility. Use physical alignment and the medieval genetic map.

At each site require both I34375 and SB676 to have a genotype probability
of at least 0.99. A homozygote fixes the candidate allele if the other
person can carry it. Retain conflicts and gaps. Where both are
heterozygous, use a uniquely compatible homozygote from the eight
previously selected modern profiles only when at least two profiles
are typed and none contradict it. Distinguish these conditional
assignments and repeat without them. Check the alleles against reads
from I34375 with two and five bases trimmed from both ends, and
report depth and conflicts. Check the eight modern profiles in turn,
leaving each out when predicting its own alleles. All these observations
contributed to selection. Unordered genotypes leave phase uncertain.

Compare shared, opposite and other copy arrangements using Genetic
Kinship on observed calls and the earlier diploid likelihood model on
spaced markers. Compare transitions and transversions and omit quarters.
Check the established I14903, ROQ7 and ROQ2 opposite-copy comparison
and the SB676, I14903 and ROQ2 comparison. Inspect all people jointly
for forced contradictions. Follow the single modern profile selected
for both intervals separately. Require at least 20 spaced sites and
10 transversions to interpret model order. Require support across
marker sets and omissions without reproducible conflicts before
proposing a continuous shared copy. Keep an indeterminate result open.

## Historical search

Use the [original registry, graph and complete bundle](../outputs/inputs.tsv),
the matching Genetic Pattern Atlas catalog and the observed Akbari
panel. Use the verified, unheld primary rows admitted by the joint
screen, excluding the 55 duplicate flags on the capture side. Retain
the original registry assay in the survey and the cleaned Norwich assay
in the copy comparison. Check master identities, relatives, prior reviews,
study membership and map provenance. Group connected relatives and flag
people used in the medieval comparisons. No geographic or calendar filter
selects a candidate.

Use the full Norwich interval, its left and right halves, its exclusive
left portion, and the medieval overlap. Divide each into ten equal
physical blocks. Rank by the even blocks starting with block zero and
hold the odd blocks out of selection. Require at least 50 observations
in each split and 12 held-out transversions. Record the number of people
observed and assessable. Score the conditional allele on single observed
calls against allele frequencies from other families, accounting for
the chance of observing the other chromosome. Use the log likelihood
ratio for half the draws coming from the template versus local background.
Use smoothed frequencies and cap contributions from rare markers.
Record calls at alleles with reference frequency at most 5% separately.

Review the 25 highest discovery scores per interval outside the original
medieval and focal group, retaining ties by identifier. Report scores on
the hidden blocks and their transversions, the strongest alternatives,
families and the date evidence. Repeat the same selection with other
medieval chromosome copies on identical markers, and with simulated
carriers and background draws at the observed masks. Require positive
discovery, withheld and withheld-transversion evidence, support beyond
the 95th percentile of the best qualifying alternative runs for the
same span, and stability without modern assignments before advancing an
outside lead. Recheck across all windows to account for the search.
Report empirical ranks as descriptive, given dependence among controls.
Treat a fragment separately from a full copy.

Compare earlier records, flanking markers and the earliest supported
observations. A reported date or an imputed match cannot establish
origin or migration direction. Keep failed, sparse and inconclusive
comparisons separate. Preserve the compact evidence and input hashes
here without changing either registry.
