# The Erfurt boy and the woman in grave 21

**The chromosome 11 match favors the copy the boy inherited from his father.** The boy in grave 50 was about 14–17 years old. The woman in grave 21 was about 18–25. Their [previously measured match](../../network_registry/family/outputs/measurements.tsv) spans 16.28 centimorgans (cM). His mother, buried in grave 19, gives us a way to ask which side of his family could account for it.

At all 57 positions where the three reconstructed genotypes could distinguish the boy's copies, the woman appears to have carried two copies of the allele he received from his father. Her direct DNA observations also favor the paternal copy, with less separation. The 57 positions are linked and most fall within one quarter of the interval. The exact extent of the match and the relationship between the two families remain open.

## A family connection across two genetic groups

[Waldman and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC9793425/) identified the mother (I14850), her son (I14853) and his younger sister (I14898) at the Ackerhof cemetery. In their analysis of genome-wide variation the three fell in Erfurt-EU, the group closer on average to European reference populations. The woman in grave 21 (I13863) fell in Erfurt-ME, the group closer to Middle Eastern references. The [burial records](outputs/identity.tsv) place her at 1250–1400 CE by cemetery context. The boy's radiocarbon range is 1288–1389 CE and his mother's is 1297–1395 CE.

The group averages leave room for a connection like this one. A boy whose genome resembles his mother's group can carry a stretch from his father that also survives in a woman from the other group. The family gives us a specific place to look for shared ancestry across that division. The father's own genome-wide affinities remain unknown. The dates and one shared stretch cannot tell us whether these people knew each other, how recently their families were connected or where an ancestor lived.

## What the two families let us reconstruct

At a position where the mother carried two copies of the same allele and the boy carried two different ones, his other allele must have come from his father, assuming correct genotypes and parentage. Where the boy carried two identical alleles, both parents transmitted the same allele. Those positions increase the number of reconstructed transmissions without helping us choose a side.

We used the [archived imputation](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) to recover transmissions across all 22 autosomes. In the second Erfurt family the sampled parent was the father in grave 53 (I14904). His daughter in grave 48 (I13869) gives information about the contribution of her unsampled mother. The [counts](outputs/families.tsv) require genotype probability of at least 0.99 in each sampled family member and compatible marker definitions.

| What we could learn | Father of the boy in grave 50 | Mother of the daughter in grave 48 |
|---|---:|---:|
| Sites with two usable genotypes | 470,134 | 545,752 |
| Both parents transmitted the same allele | 393,629 | 448,981 |
| The two parents transmitted different, identifiable alleles | 39,080 | 48,488 |
| **Total transmissions resolved for the absent parent** | **432,709** | **497,469** |
| Two possible assignments remain | 37,383 | 48,238 |
| Incompatible genotypes | 42 | 45 |

Each [chromosome file](outputs/products.tsv) describes transmissions to one child. These records preserve uncertainty at individual positions. They do not reconstruct either absent parent's complete genome. The second family checks the calculation with the parental roles reversed. Neither family supplies an independently sequenced missing parent against whom to measure accuracy.

## Which copy fits the woman?

We held the [original interval](DESIGN.md) fixed at chromosome 11, bases 93,627,639–110,701,645 on GRCh37. We could assign both transmissions at 2,850 positions. Of these, 241 distinguish the boy's parental copies. The woman had a confident heterozygous genotype at 139 of those positions, compatible with either copy. Another 45 lacked a confident genotype. The remaining **57 positions** distinguish the alternatives, including ten transversions, substitutions less susceptible to common forms of ancient DNA damage.

| Observation in the woman | Agrees with the paternal allele | Agrees with the maternal allele |
|---|---:|---:|
| Reconstructed homozygotes | 57 | 0 |
| Transversions among those homozygotes | 10 | 0 |
| Directly sampled alleles | 65 | 40 |
| Transversions among those observations | 16 | 6 |

The [two comparisons](outputs/direction.tsv) reuse historical DNA. A single directly sampled allele may come from either of the woman's chromosomes. All three focal records carry damage warnings. Both [original marker checks](outputs/pairs.tsv) still supported the boy's match with the woman. Neither passed for his mother.

His sister had just one and three transversions in the respective checks, too few to assess the connection. Among the 241 positions distinguishing the boy's copies, his [sister's record](outputs/sister.tsv) covers 15. Six observations differ from the allele their mother was inferred to carry on both copies. None of the 15 is a transversion. Whether the siblings received the same paternal stretch remains unresolved.

There is a bias in choosing sites where the mother has two identical alleles. Common alleles often meet that condition. We therefore compared the woman with [eight other Erfurt-ME individuals](outputs/comparators.tsv) at the very same positions, requiring at least two comparison observations per site. Among 96 eligible direct observations the woman carried the paternal allele 61 times. The comparison frequencies predict about 27. Among 56 eligible imputed homozygotes she carried it 56 times, against about 17 expected. Both halves favored the paternal side, as did each comparison after dropping one quarter of the interval or one reference person.

## How far the result holds

Three checks limit the interpretation.

- **The evidence is uneven along the chromosome.** The third quarter supplies 43 of the 57 informative homozygotes. The last supplies one. Raising the genotype requirement to 0.999 retained 35 paternal observations and no maternal ones. Relaxing it to 0.95 gave 72 paternal observations and [one conflict](outputs/conflicts.tsv) at base 95,830,567. A direct observation also carries the maternal allele there. The length of continuous sharing remains uncertain.
- **Direct data alone give less resolution.** Both [capture records](outputs/captures.tsv) favored the paternal copy overall. They describe the same woman and have overlapping library identifiers. In a separate [check using no imputed genotypes](outputs/direct_triples.tsv), mother and son differed at 80 positions where all three people had a direct observation. The woman agreed with the boy at 47 and his mother at 33. Outside the common imputation grid, only six such positions remained, two agreeing with the boy. The direct observations alone leave considerable uncertainty.
- **A directional preference can arise in other burials.** In an [exploratory exchange of roles](outputs/decisions.tsv), none of the eight comparison people met the paternal stability rule. One met the maternal rule. The original boy–woman match was selected for previous evidence of sharing. These comparisons offer context for that match. Applying the direction test by itself to other people could produce misleading family assignments.

The family lets us propose a paternal origin for an existing match. The father remains an inference from mother and son. Counting him as another sampled person would count the boy's inheritance twice. The public panel and placement routes remain unchanged.

[Reproduction and data guide](REPRODUCE.md) · [Original design](DESIGN.md) · [Checks specified after the first result](DIAGNOSTICS.md) · [Public inputs](outputs/inputs.tsv)
