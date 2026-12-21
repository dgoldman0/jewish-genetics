# What happens when a historical match becomes the starting person?

**Genome-wide discovery found people who could help predict the starting person's DNA. That advantage ended at the next person on the original path.** We can use a historical match to look for a family or a wider community around that person. To carry a particular stretch farther back, we still need evidence that the next person shared that stretch.

Consider the person buried at Hvar-Radošević in Croatia between 300 and 500 CE, recorded as I33886. In the [previous search](../../modern_placement/04_backward/README.md), a pair of modern Ashkenazi participants led to an Erfurt burial and then to this person on chromosome 12. Starting afresh at Hvar, we recovered two people from the same cemetery already recorded as second-degree relatives. Both emerged even when we set chromosome 12 aside. The [earlier Mediterranean screen](../../medieval_jewish_kinship/outputs/stage4a_med_within_site_kin.tsv) had also found both pairs.

That gave us a test. We returned to chromosome 12 and compared the two relatives with people from the same site of similar coverage and laboratory method. Away from the selected intervals, the relatives predicted the Hvar person's observed DNA better by **2.05 percentage points of mismatch**. At gaps in the Hvar person's DNA on the original stretch, the relatives did worse at predicting the Erfurt person by **1.60 percentage points**. The family at Hvar is informative about the person buried there. The medieval connection remains a lead on one region of one chromosome.

## Starting at each person's own date

We used both historical people from each of the [17 paths involving Erfurt or Tàrrega](../../modern_placement/04_backward/outputs/focal_paths.tsv). The resulting 28 people include 11 from those cemeteries and 17 from elsewhere. Each person could lead to anyone in the 5,137-person public panel with the same or an earlier mean date. The panel reaches back to 500 BCE. We counted an unordered pair once. The [standalone search](REPRODUCE.md) accepts any eligible historical starting record without a modern match.

We screened all 22 autosomes using the mismatch and segment methods from the historical kinship work. A pair needed at least 3,000 shared observations, including 600 transversions, the changes less sensitive to typical ancient DNA damage. Of 87,334 possible pairs, [87,182 met both requirements](outputs/exposure.tsv). Of these, 28,273 fell outside the pair sets of the earlier medieval and Mediterranean screens. We ran the two-state segment model on 2,879 pairs, including all 17 original pairs and the controls. The [registered thresholds](DESIGN.md) require evidence across the genome, both allele directions and localized stretches on both marker sets.

We found **104 candidate pairs involving 103 partners**. Of those pairs, 100 came from the additional comparisons. The search also returned the [established Tàrrega pair](../../medieval_jewish_kinship/README.md) ROQ2 and ROQ13. None of the [17 original pairs](outputs/original.tsv) reached both genome-wide score thresholds. Their mean dates differ by 138 to 1,687 years. Shared ancestry across such spans can leave a local match long after a close-family screen loses sensitivity.

Most of the growth was within communities. Of 104 pairs, 101 involved the same locality or sites less than 10 kilometres apart. In 97 pairs the two mean dates were identical. The other seven had earlier mean dates, and all seven published ranges overlap. **The network grew around people who could have been contemporaries. The dates leave the order of generations open.**

## Three leads between sites

All three [cross-site candidates](comparison/outputs/links.tsv) passed again after removing the chromosomes that first drew attention to the starting people. The two runs share most of their DNA observations. Their agreement measures sensitivity to the original chromosome.

| Starting burial | Partner | Distance | Published ranges in CE |
| --- | --- | ---: | --- |
| Leobersdorf, Austria (LEO098) | Kunszállás, Hungary (KFJ033) | 295 km | 650–800 and 550–850 |
| Leobersdorf, Austria (LEO098) | Kunpeszér, Hungary (KUP027) | 246 km | 650–800 and 550–700 |
| Mödling, Austria (MGS292) | Csokorgasse, Vienna (CSK032) | 16 km | 650–800 and 600–800 |

The Leobersdorf leads came through an Erfurt interval first selected by two modern participants from the Buryat comparison group. The Mödling lead came through an Erfurt interval selected by two modern Ashkenazi participants. Both routes return us to Avar-period communities. The presence of Erfurt on a path gives us a question about shared DNA. The identities of the people in the Avar-period graves cannot be inferred from that path.

[Wang and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11864967/) already report shared DNA between each of these site pairs. Their [supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11864967.1/41586_2024_8418_MOESM3_ESM.zip) give [between-site totals](comparison/outputs/between.tsv), including 451 of 17,050 Mödling–Csokorgasse comparisons with a shared segment longer than 20 centimorgans. That table gives no individual names for those comparisons. All three pairs above lack a direct family annotation in the public ancient DNA release. Their novelty and degree of relationship remain open.

## What another person contributes

For prediction we ran discovery a second time, omitting every chromosome that selected either starting person in a comparison. We kept the reference calibration fixed. This gave 108 segment candidates, 102 of which also passed the full search. We used the withheld results alone to choose partners. At each test position we required five other people from the partner's site, period, laboratory method and coverage class with observations at that same position. Each starting person contributed equally after averaging over eligible partners.

![Mismatch reductions on withheld chromosomes for the six starting people with enough comparison data](figures/predictions.svg)

The [first test](outputs/transfer.tsv) used 98 distinct partners. On the withheld chromosome outside the original intervals, mismatch fell from 24.64% with peers to 22.70% with partners. The average improvement was **1.95 percentage points**, or 2.13 points on transversions. All six starts improved. Omitting each partner site in turn left gains of at least 1.62 points overall and 1.88 points on transversions.

The second test used 78 distinct partners to predict the person at the opposite end of each original interval where the start had no call. In all six assessable directions the prediction ran from an older burial toward Erfurt or Tàrrega. Mismatch rose from 25.36% to 27.45%. Five of the six starts did worse. On transversions the average disadvantage was only 0.28 points and changed sign under some site omissions. The [second prediction](comparison/outputs/decisions.tsv) failed the prespecified rule. The reverse direction, from medieval relatives toward an older burial, lacked an assessable test here.

Only six of 28 starts supplied these comparisons. They came from four intervals, and three shared a single Erfurt match on chromosome 15. The [exploratory split](comparison/outputs/subsets.tsv) showed a 2.26-point gain for the starting person's own DNA using annotated partners and a 1.05-point gain using the other partners. The latter estimate draws on four starts. A useful partner can share the local population history, a family connection, or both. These results apply to the sampled people with sufficient coverage and peers.

## Where the screen needs work

The 72 annotated pairs all reached the two numerical genome thresholds. The requirement for positive excess sharing of both allele types across both marker sets retained 62. The segment criteria retained 55. All seven annotated cross-site pairs came from the same Hungarian family cluster and failed the allele requirement in the full search. Even the established Tàrrega pair lost its place when we removed chromosome 1. Its alternate-allele excess fell just below zero (−0.0001), with substantial segment evidence still present.

Removing that requirement in an [exploratory comparison](comparison/outputs/filters.tsv) recovered all seven cross-site relationships. It also increased the candidate count from 104 to 562 and admitted 16 of the 600 comparison pairs, up from zero. These comparison pairs can include genuine relatives. Of the 87,182 tested pairs, 1,760 reached the all-marker cutoff of 4.43, and none scored −4.43 or lower. That imbalance cautions against interpreting these scores as draws from a single symmetric reference distribution.

Leobersdorf illustrates the problem. One starting person accounted for 61 same-site segment candidates. Among the 35 without a family annotation, 31 had published estimates from both KIN and BREADR, two methods for estimating close relatedness. Both classified all 31 as unrelated. Among the 26 annotated candidates, KIN classified 10 of the 23 with estimates as related and BREADR classified nine. The [comparison](comparison/outputs/benchmark.tsv) reuses the same ancient genomes. Its scope is agreement among methods, and missing rows contribute to neither count.

For the placement model, a match therefore opens a new search at a dated person. We retain the partner's own evidence, the original interval and the [checks on each prediction](outputs/prediction.tsv) separately. Only prediction of the starting person's own DNA met the criterion for further use. A relative who inherited a different chromosome copy can be informative across the genome and uninformative on the exact stretch that led us there. Establishing a particular relationship through read-level checks or independently reconstructed chromosomes remains a separate task for the primary kinship study.

[Study design](DESIGN.md) · [Reproduction and checks](REPRODUCE.md) · [Exploratory comparisons](comparison/PLAN.md) · [Individual dates, assays and quality flags](outputs/people.tsv)
