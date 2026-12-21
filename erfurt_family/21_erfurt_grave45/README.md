# Was the woman in Erfurt grave 45 related to the children through their father?

**The evidence weighs against a close paternal relationship. A more distant connection through either parent remains possible.** The boy shares a stretch of chromosome 5 with the woman. His sister's strongest comparison with her lies on chromosome 1. When we consider the children's DNA together with their mother's, we find little reason to attribute both observations to the same branch of the family.

The woman in grave 45 (I13867) was at least 50 years old. The boy in grave 50 (I14853) was about 14–17 and the girl in grave 51 (I14898) about 10–13. Their mother, the woman in grave 19 (I14850), was about 40–50. The [burial records](outputs/people.tsv) place all four in medieval Erfurt's Jewish cemetery. The published genetic groupings place the mother and children in Erfurt-EU and the older woman in Erfurt-ME. A close relationship would let us trace a family across those two groups. The labels alone tell us little about how these people understood their ties to one another.

## What changed when the mother and both children entered the comparison

The [search through the daughter](../20_erfurt_daughter/README.md) began with alleles she appeared to have inherited from her father. In her strongest window the woman agreed at all nine positions where we could compare them directly. Those positions had already been selected for their likely paternal origin. To ask which side of the family could explain the resemblance, we returned to the original single-allele observations from all four people.

We compared [18 possible family histories](outputs/histories.tsv) with both maternal relationships fixed. The model follows the DNA that an unsampled father could have passed to each child. It counts each person's observation once. The family records supplied the relationships to test. The network rankings, imputed genotypes and reconstructed paternal alleles supplied no extra observations.

We first set aside chromosomes 1, 4 and 5, where the original leads lay. On the [other 19 chromosomes](outputs/training.tsv), the strongest result pointed **toward the mother**. The two best histories put the woman at fifth or sixth degree to the children through their mother. Both were near the distant end of the tested range. On transversions, which are less sensitive to common ancient DNA damage, both a distant relationship and ordinary sharing within Erfurt remained plausible.

The scores below give differences in natural log likelihood relative to a family with full siblings and no recent relationship to the woman. Positive values favor the named history. We [fixed the leading history on each side](outputs/choices.tsv) separately for each marker set before testing the three reserved chromosomes. The two marker sets share observations.

| Comparison | Initial 19 chromosomes, all markers | Initial 19, transversions | Reserved 3, all markers | Reserved 3, transversions |
|---|---:|---:|---:|---:|
| Best paternal history from the initial fit | +1.73 | −1.86 | −0.84 | −0.27 |
| Best maternal history from the initial fit | +4.12 | −0.47 | −1.36 | +0.42 |
| Great-grandmother through both parents | −26.84 | −35.21 | −11.51 | −5.26 |
| Number of positions | 24,076 | 9,871 | 5,954 | 2,361 |

The maternal history led in all 19 [chromosome omissions](outputs/omissions.tsv) on the main test. Its advantage largely depended on chromosome 12. Removing that chromosome left just **0.13 log units** between the leading maternal history and the best family with no recent connection to the woman. On chromosome 12 itself, the maternal history scored +2.81 overall, +2.58 [with the girl hidden](outputs/influence.tsv) and +0.91 with the boy hidden. The corresponding transversion score with all four present was −0.27. The strongest evidence for a maternal connection comes largely from the boy and his mother.

The woman also showed stronger maternal evidence than [all nine other Erfurt people](outputs/controls.tsv) on matched positions in the main comparison. On transversions she exceeded four of nine, including two of five from her own genetic group. For the paternal comparison she exceeded seven of nine on the main test and one of nine on transversions. The same people and many of the same markers recur across these comparisons. The counts describe this community and cannot supply an independent probability of kinship.

## What remains of the original leads

On chromosome 5 the [earlier segment analysis](../../medieval_jewish_kinship/outputs/stage3a_te32_uhmm_allpairs.tsv) called an 11.09-centimorgan match between the boy and the woman. It reported no segment of at least eight centimorgans between his mother and the woman. The boy also passed both [earlier direct checks](../20_erfurt_daughter/outputs/family.tsv) at the original bounds. In that interval the frozen paternal histories gained just +0.22 log units on all markers and +0.11 on transversions. Those small gains are consistent with the older observation. They carry little information about the relationship that produced it.

In the girl's strongest chromosome 1 window, the new selection left only **three transversions where we could compare her directly with the woman**. The chromosome 4 window had eight. Across the [four original windows](outputs/predictions.tsv), each leading one-sided history gained less than a quarter of a log unit in any single test. We kept the two overlapping chromosome 1 windows separate. The earlier search drew on the same genomes, so agreement here measures consistency.

## How far the family comparison can reach

We [simulated 576 families](outputs/power.tsv) with the same missing observations, including the girl's sparse coverage. The table counts cases in which both marker sets retained only the correct parental side. A side can be clear even when the degree remains uncertain.

| Simulated relationship to the children | Through the father | Through the mother |
|---|---:|---:|
| Grandmother or aunt, second degree | 64 of 64 | 64 of 64 |
| Great-grandmother or great-aunt, third degree | 63 of 64 | 63 of 64 |
| Half great-aunt, fourth degree | 28 of 32 | 31 of 32 |
| Half first cousin of a parent, fifth degree | 13 of 32 | 30 of 32 |
| Half first cousin of a grandparent, sixth degree | 4 of 32 | 15 of 32 |

The mother provides direct observations on her side of the family. For the father we have only what reached the children. That difference matters most among more distant relatives. At fifth and sixth degree the two marker sets **never jointly isolated the correct side and degree** in these simulations. In the 96 families with no recent connection, the two tests agreed on a parental assignment in zero cases. Many of those families remained unresolved. The simulation represents the specified pedigrees and founder frequencies. Repeated distant relationships within the community could produce different results.

In the actual family, even the better of the two close paternal histories for a grandmother or aunt scored about 30 log units below the full-sibling family with no recent link on the main test and 43 below it on transversions. Together with the simulation results, this makes a close paternal explanation difficult to sustain. The [registered criteria](outputs/assessment.tsv) support no assignment of parental side or degree. The chromosome 5 match remains a useful observation in its own right. The network and recorded family relationships stay unchanged.

[Study design](DESIGN.md) · [Additional reference and chromosome checks](SENSITIVITY.md) · [Methods, limitations and reproduction](REPRODUCE.md)
