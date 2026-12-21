# Two Erfurt matches at the same place on chromosome 5

**The boy in grave 50 and the man in grave 44 appear to match different copies of the woman’s chromosome 5.** The woman in grave 45 could carry an allele matching each of them at all 26 positions where their inferred genotypes conflict. Those conflicts weigh strongly against all three sharing one continuous inherited copy. The evidence for the woman’s match with the boy remains stronger than the evidence for her match with the man.

All three were buried in medieval Erfurt’s Jewish cemetery. The [burial register](outputs/people.tsv) puts the boy, aged about 14–17, in the Erfurt-EU genetic group, and the man, aged about 18–25, and the woman, aged at least 50, in Erfurt-ME. The age ranges describe age at death. They give us little help in ordering the three births.

The boy (I14853) and the man (I13865) first drew our attention because they shared a published Y-chromosome label. They also had overlapping [reported matches](outputs/intervals.tsv) with the woman (I13867). The boy’s interval measured 11.09 centimorgans and the man’s 10.05. They overlapped for **9.35 centimorgans**, enough to ask whether we had found a second witness to the boy’s paternal inheritance.

![The two reported chromosome 5 matches overlap. Opposing genotypes in the males occur in several parts of the overlap.](overlap.svg)

## Where the males differ

At position 81,837,045 the boy’s inferred genotype was TT and the man’s was GG. The woman’s was TG. Four original DNA templates from the boy carried T and two from the man carried G. The woman could match the boy on one chromosome and the man on the other. At that position a single copy could never supply both alleles, assuming accurate genotypes.

We saw the same pattern across the overlap. Each male separately had **zero opposing homozygotes with the woman**. At each of the 26 positions where the males were homozygous for opposite alleles, the woman was inferred to carry both. The [stricter genotype check](outputs/assessment.tsv) retained 17 of these conflicts.

| Minimum genotype probability for all three | Comparable positions | Opposing male genotypes | Of those, transversions |
|---|---:|---:|---:|
| 99% | 1,026 | 26 | 7 |
| 99.9% | 746 | 17 | 6 |

The [original reads](outputs/read_checks.tsv) covered 11 of the 26 positions in the boy and nine in the man. They agreed with the predicted allele in every covered case. Both had observations at [four positions](outputs/paired_reads.tsv), including the transversion above. At 16 of the 26 positions the public archive also records a direct observation from the woman. Eleven agree with the boy and five with the man. Each observation checks one allele. The inference that she carried both at each site depends on imputation. The reads also contributed to the original analyses.

The [stored chromosome copies](outputs/phase.tsv) tell a similar story with an important limitation. Requiring the same copy in the woman left at least 193 disagreements among 1,026 positions. Letting her supply different copies reduced that to 118. The copy matching the boy changed three times across the 26 distinguishing positions. Even in two [known parent–child pairs](outputs/copy_checks.tsv), the best fixed copies disagreed at 88 of 1,099 and 139 of 1,444 positions. The observed genotypes support two different matches more strongly than the archived phase can trace either one continuously.

## What the boy inherited

Across the overlap the boy and woman passed both [direct checks](outputs/direct.tsv). The man passed one with each of the other two. The original chromosome 22 comparison between the males again failed both checks. Three of 16 [other Erfurt comparisons](outputs/control_counts.tsv) produced fewer conflicts than grave 44 on matched positions. Seven did better and one tied on transversions alone.

The boy’s mother in grave 19 gives us a way to ask which parent transmitted his matching alleles. At the 35 positions where the woman’s high-confidence genotype distinguished the boy’s two parental contributions, **33 favored the paternal allele and two favored the maternal allele**. All seven informative transversions favored the father. The woman’s directly observed alleles favored him by 28 to 16 overall and six to zero on transversions. The [daughter’s comparison](outputs/votes.tsv) had just two informative paternal observations in this interval before requiring a target call. These linked positions represent one stretch of DNA.

This distinction matters for the [earlier grave 45 investigation](../21_erfurt_grave45/README.md). A boy can inherit a chromosome stretch from his father that also occurs in another family. Establishing whose copy he received still leaves open how many generations separate the families.

## What became of the Y match?

The published register gives ten of the 33 Erfurt people a Y label. Three share the coarse label R1b1a1b1b. Eight of those ten people were in the discovery panel. Starting with the boy, [Discovery 0.8](outputs/searches.tsv) recovered the men in graves 44 and 53. Switching to the more specific archive labels returned **no exact match**.

| Burial | Automatic terminal assignment | What the original reads support |
|---|---|---|
| 50, the boy | R-FGC14608 | The shared upstream branch R-M12149. No observation on the ten checked markers specific to his assigned path beyond the split. |
| 44, the young man | R-Y19847 | Three derived markers on R-Y19847, including two transversions. Each has one template. |
| 53, the other father | R-Y35893 | The public array supports the upstream branch. The original read check covered graves 50 and 44 only. |

The [YFull tree](https://www.yfull.com/tree/R-Z2103/) places the three assignments on separate branches. At one marker on the man’s branch, Y19858, he carried the derived allele and the boy the ancestral allele. The boy also had the ancestral state at an earlier marker on that path. Only Y19858 was directly observed in both males beyond the split. It is a transition. Our [criterion](READ_CHECK.md) required two direct differences including a transversion. Requiring two templates at each marker also removed all three positive calls for grave 44. The results weigh against an uninterrupted recent father-to-son connection. [Discovery retains the comparison as unresolved](outputs/lineages.tsv).

Mitochondrial labels tell a separate story. The boy, his sister and their mother share U1b1. Grave 44 carries L2a1l2a and grave 45 carries K1a1b1a. The [known family test](outputs/trios.tsv) retained both full siblings and maternal half siblings. The mother could transmit the same mitochondrial lineage in either case.

## The five-person pedigree

We compared the two children, their mother and the people in graves 44 and 45 under [25 explicit histories](outputs/histories.tsv), representing the children’s father as unsampled. Across the 14 chromosomes set aside from all the earlier leads, the main fit preferred the family with neither additional recent relationship. On transversions a distant relationship through the mother led by just 0.19 natural log units. The [full comparison](outputs/fits.tsv) also retained the family with neither additional relationship. It stayed within two log units of the lead through [every chromosome omission](outputs/omissions.tsv).

On all 22 chromosomes the hypothesis that grave 44 was the boy’s paternal uncle fell 49.07 log units below that baseline on all markers and 21.32 below it on transversions. The paternal first-cousin comparison fell 18.61 and 5.37 below. For paternal second cousins the two results were −2.63 and +0.27. The evidence gives us little reason to place the man in the boy’s close paternal family. More distant connections through either parent remain possible.

The network helped locate a woman who may preserve two different ancestral connections in the same interval. **Following the boy’s paternal match through her to the man in grave 44 would join two different alleles at key positions.** We retain the two original observations separately and leave the network and recorded pedigrees unchanged.

[Registered design](DESIGN.md) · [Y marker check](Y_CHECK.md) · [Additional checks](HISTORIES.md) · [Original read plan](READ_CHECK.md) · [Methods and reproduction](REPRODUCE.md)
