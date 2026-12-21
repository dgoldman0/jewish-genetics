# Did the two Erfurt children share a father?

**The joint DNA comparison favors full siblings.** The boy in grave 50 (I14853) and the girl in grave 51 (I14898) shared a mother, the woman in grave 19 (I14850). When we hid the children's recorded relationship, her two family links left open the possibility that they had different fathers. Across the autosomes, both ways of selecting transversions favored a shared father. This agrees with the [recorded first-degree sibling relationship](../../diaspora_survey/outputs/controls.tsv). The original identification also drew on genetic evidence, so the agreement measures consistency within a known family.

The result gives us a reason to look for a second transmission from the father whose DNA we [partly reconstructed through his son](../15_erfurt_transmissions/README.md). Where the girl inherited the same paternal copy as her brother, her DNA could help check his inferred paternal alleles. Elsewhere she may preserve parts of their father's other copy. Her sparse observations limit that comparison. The [chromosome 6 match](../../erfurt_chromosome6/18_erfurt_dating/README.md) remains undated and its branching order unresolved.

## What the mother adds

The [original network search](../../network_registry/family/README.md) found one route between the children through their mother. The [replay](outputs/search.tsv) recovered that route when it included the documented family links. Measured segments alone supplied no intermediary. Of [70 histories tested](outputs/models.tsv), two fit the recorded parent–child roles and birth ranges. One gives the children a shared father. The other gives them two unrelated fathers.

For this project's first joint fit of the family, we let all 70 histories compete on DNA alone. On each primary marker set the mother with two full siblings ranked first. The table compares the two histories consistent with her recorded role. Each number in the last three columns is the log likelihood for full siblings minus that for maternal half siblings, in natural log units. The [design](DESIGN.md) retains both possibilities within two units of the best fit. This margin describes separation between models. It gives no probability of paternity.

| Marker selection with 28 Erfurt references | Positions in joint fit | Positions observed in both children | Children alone | Each child with mother at separate positions | All three together |
|---|---:|---:|---:|---:|---:|
| All markers | 26,484 | 5,464 | +21.25 | 0.00 | +19.90 |
| Transversions selected after spacing | 4,613 | 898 | +4.17 | 0.00 | +4.13 |
| Transversions selected before spacing | 9,694 | 1,979 | +9.10 | 0.00 | +10.99 |

The distinction came from [comparing the children directly](outputs/comparison.tsv). When we used a separate set of positions for each mother–child comparison, the two histories tied every time. Including their mother in the joint fit helped distinguish full from half siblings on the revised transversions. The children alone separated them slightly better across all markers.

The preference met the [registered criteria](DESIGN.md) and survived [omitting each autosome in turn](outputs/omissions.tsv). The revised transversion differences ranged from +9.08 to +12.24. Leaving out chromosome 6 entirely gave +9.94.

## What changed with the transversion check

The [public sample records](outputs/people.tsv) carry damage warnings for the mother and son. The girl has observations at just 117,038 sites on the capture panel, compared with 523,679 for her brother. Transversions offer a check less sensitive to common ancient DNA damage. The original procedure spaced all markers at least 0.05 centimorgans apart, then selected transversions. An earlier transition could displace a nearby transversion. Selecting transversions first more than doubled the positions observed in both children. The two [transversion sets](outputs/maps.tsv) share 4,322 positions, so their results are correlated. The all-marker comparison stayed identical.

We [simulated 512 families](outputs/trials.tsv), half of each type, with the same missing observations and reference counts. Each family supplied the same underlying DNA to all three comparisons. The two maternal relationships were given.

| Marker selection | Correct history alone | Both retained | Wrong history alone |
|---|---:|---:|---:|
| All markers | 510 | 1 | 1 |
| Transversions after spacing | 414 | 90 | 8 |
| Transversions before spacing | 483 | 23 | 6 |

Selecting transversions first raised [recovery of the correct history alone](outputs/power.tsv) from 80.9% to 94.3%. It resolved 72 additional families correctly and lost three previously correct decisions. This measures performance under two simple pedigrees with an assumed allele error rate of 0.5%. Related fathers, further shared ancestors and correlated errors could make real families harder to distinguish.

## Why the smaller reference set matters

All three relatives had the same capture assay. Restricting the reference group to the 21 people with that assay alone left far fewer sites with 14 or more reference observations. Only 690 transversions survived the revised selection, including 161 observed in both children. Full siblings still ranked ahead of maternal half siblings by +0.68, within the two-unit margin. The all-marker difference was +1.90. Without the parental constraints the transversion fit ranked all three people as siblings, in conflict with the recorded maternal relationships and the all-marker result.

In a [supplementary comparison](SUPPLEMENT.md) we kept those same 690 positions and restored the wider group's allele counts. The difference was still small at [+0.42](outputs/fixed.tsv). Most of the loss arose from which positions remained available. With the restricted observations, the revised procedure [retained both possibilities in 380 of 512 simulated families](outputs/capture_power.tsv). The restricted fit therefore offers little resolution. The wider comparison remains sensitive to how well the Erfurt reference people represent this family's background.

The [separate Genetic Kinship package](outputs/replay.tsv) reproduced the original implementation's 840 all-marker and revised transversion scores across both reference groups. The measured network, modern placements and recorded pedigree remain unchanged. [Reproduction and verification](REPRODUCE.md) describe the inputs and checks.
