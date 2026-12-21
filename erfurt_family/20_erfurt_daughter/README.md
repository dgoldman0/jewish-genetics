# What the Erfurt daughter adds to her father’s reconstruction

**The girl in grave 51 gives us evidence of paternal alleles her brother never received.** Across 772 positions, her DNA carries an allele that both her mother and brother appear to lack. If the children shared a father, these differences give us both of his alleles at those positions. The daughter's strongest comparison on chromosome 1 points to the same woman in grave 45 whose DNA had drawn attention through the boy on chromosome 5. Her relationship to the children remains open.

The girl (I14898) was about 10–13 years old, her brother in grave 50 (I14853) about 14–17 and their mother in grave 19 (I14850) about 40–50. The [family comparison](../19_erfurt_pedigree/README.md) favored full siblings over maternal half siblings. The evidence for a common father was strongest with the wider Erfurt reference group. Two different fathers could also account for individual differences between the children.

## What we can recover

We have one sampled allele at a time from the girl. Suppose her mother carried two copies of A, and we see G in the girl. Assuming correct genotypes and parentage, her father transmitted G. If her brother carried two copies of A, his father transmitted A to him. A shared father would have carried both A and G. Seeing A in the girl would leave its parental origin open.

The [earlier study](../15_erfurt_transmissions/outputs/sister.tsv) counted observations from the girl by chromosome. We reproduced those counts, applied the same regional exclusions as the [search through her brother](../16_erfurt_search/README.md) and separated the [2,583 usable paternal observations](outputs/transmissions.tsv) by what they add.

| What the girl tells us | All markers | Transversions within that count |
|---|---:|---:|
| She received the same paternal allele as her brother | 1,182 | 188 |
| She received a different paternal allele | 772 | 126 |
| She supplies an allele where his genotype fell below the confidence requirement | 629 | 123 |

The 629 newly covered positions expand the search from 427,569 to 428,198, a gain of 0.15%. The larger gain lies in the 772 differences. A search through the boy alone could miss a relative who inherited the copy his sister received. We can locate individual differences without yet knowing which alleles lay together along either of the father's chromosomes.

## Do the differences follow stretches of DNA?

We divided each autosome into intervals of four centimorgans (cM). We used one type of marker, transitions, to flag intervals where the children appeared to receive different paternal alleles. We then examined transversions, which we had withheld from the choice of intervals.

Two [predictions](outputs/regions.tsv) held. Where the boy and mother appeared to carry two copies of the same allele, the girl showed a different allele at **94 of 2,645 positions (3.55%)** in flagged intervals and **32 of 3,564 (0.90%)** elsewhere. Where the boy's paternal allele differed from his mother's, his sister repeated it less often in flagged intervals, 20.5% against 39.1%. Both effects survived omitting any single chromosome. None of 999 random shifts of the flags along the chromosomes produced either effect at its observed strength. Both marker types indicated differences in 76 intervals across 16 chromosomes.

![Paternal differences by chromosome, with observations from both marker types in 76 intervals on 16 autosomes](figures/paternal_differences.svg)

For example, from 77 to 81 cM on chromosome 5, the [five differences](outputs/blocks.tsv) include three transitions and two transversions. Direct observations in the mother and boy agree with their inferred genotypes at four of those five sites, including both transversions. The intervals locate evidence. Their boundaries do not identify crossovers.

Ancient DNA damage and mistaken imputation could produce some differences. Raising the genotype probability requirement from 0.99 to 0.999 retained 519 of the 772 differences and both regional trends. At 331 of the 772 positions, direct observations supported both inferred homozygotes. [Requiring that support](outputs/observed_regions.tsv) reduced coverage substantially. Both trends kept their direction. The random shifts matched or exceeded the excess of differences in 244 of 999 trials, and the decrease in repeats in nine. The aggregate pattern gives stronger grounds for pursuing the second copy than any isolated marker does.

## Why the woman in grave 45 stands out

The woman (I13867), [estimated to have been at least 50](outputs/people.tsv) when she died, had already [stood out on chromosome 5](../16_erfurt_search/README.md) through the boy. He and his mother belong to the published Erfurt-EU group and the woman to Erfurt-ME. A connection through the father could help explain why both children show local similarities to this woman across the two groups. Shared background and selection across many windows could also produce these similarities.

We [searched 813 windows in 15 other Erfurt people](outputs/screen.tsv) using the girl's 772 different alleles and 629 newly covered positions. **The two highest scores both involved grave 45 on chromosome 1.** Their windows overlap by eight centimorgans. Five of the nine direct agreements in the leading window also occur in the second. We count them as one regional lead.

- **Chromosome 1, 27–39 cM.** The woman [agreed at all nine directly comparable sites](outputs/lead.tsv), including two transversions. Eight agreements involved alleles the boy appears to lack. Only two of the ten inferred differences between the children here had direct observations from both the mother and the boy. We also checked positions where the mother's genotype left the parental origin open. The woman's inferred genotypes [excluded the girl's allele](outputs/withheld.tsv) at 7 of 59 such sites (11.9%), compared with 20.8% outside the window. Each of the woman's estimated chromosome copies disagreed at least twice across the assigned sites. The two direct checks outside those sites gave one sparse result and one failure.
- **Chromosome 4, 57–69 cM.** This was the only one of 361 compatible windows to [pass both direct checks](outputs/family.tsv) for the girl after removing assigned sites. Her brother and mother each passed one. Only two newly covered sites contributed to the score. The woman’s genotypes excluded four of the eight paternal alleles the children appear to share there. This weighs against a continuous paternal match.
- **Chromosome 5, 88.83–99.91 cM.** The boy again passed both direct checks and his mother passed neither. The girl had too few observations for either check. The earlier comparison stands on its own evidence.

The [search control](CONTROL.md) compared the best match with the strongest result after exchanging the right halves of windows among people in the same Erfurt group. The group sizes made the registered 5% threshold unreachable. No pairing of different people across the two halves matched the leading chromosome 1 score. Every permutation keeping the woman's own halves together tied it. The [exact probability of a tie](outputs/exact.tsv) under this exchange is therefore one in nine. None of the windows met all the discovery criteria.

## What happens to the earlier leads?

At the [earlier bounds](outputs/prior.tsv) on chromosome 11, the girl repeated six of the boy's paternal alleles. Five were comparable with grave 21 and the woman's inferred genotypes permitted all five. All six were transitions. On chromosome 8, the woman in grave 41 lacked four of six alleles that distinguished the girl from the boy. Different paternal inheritance in the two children could account for that difference.

In the [chromosome 6 interval](../../erfurt_chromosome6/18_erfurt_dating/README.md) the daughter supplied three paternal observations. None overlapped the four modern participants’ aligned array. The existing match gains no new test of continuity or age. The network and recorded pedigrees remain unchanged.

[Design](DESIGN.md) · [Diagnostic checks](DIAGNOSTICS.md) · [Family comparison](FAMILY.md) · [Reproduction and limitations](REPRODUCE.md)
