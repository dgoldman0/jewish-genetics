# Converso ancestry and chromosome sharing

**Study closed on 22 December 2026. The [manuscript is retired](retired/README.md).** In two Latin American datasets, a larger fraction of participants matched Jewish reference samples over short intervals than in the selected controls. The study could neither establish that the matches came through Iberian converts to Christianity nor estimate how often that occurred. It leaves the historical question open.

The most informative lead is a [chromosome 2 interval](#the-most-informative-overlap) where five pairwise matches among four people overlap. It motivated a [toolkit proposal](TOOLKIT_IDEA.md) to test whether all four inherited the same copy.

The [original plan](PLAN.md) asked whether a segment inherited from a common ancestor, called identity by descent (IBD), could distinguish this route from wider Iberian, Mediterranean and North African sharing or more recent migration. Even an inherited segment shared with a person buried at Tàrrega in 1348 could have entered both families centuries earlier. Its presence alone cannot date passage through Iberia or the Americas, identify a particular ancestor or establish a conversion. The study withdraws its individual ancestry labels, the claim of a calibrated prevalence difference and the interpretation of the second dataset as confirmation.

## What the screens found

The first two searches used the same 1,218 people from the 1000 Genomes Project. The medieval search started with seven imputed genomes from Tàrrega and 24 from Erfurt. The modern search started with 87 Jewish reference samples from Behar and colleagues (2013). Each search scored pairs, then checked whether another reference was compatible with the interval. The table counts people at each step. “Extra support” means the interval passed the study's compatibility and frequency filters. The last column restricts the preceding column to matches involving a Sephardic, North African Jewish or Tàrrega reference. The columns overlap.

| 1000 Genomes group | People | Medieval pair | Medieval pair with extra support | Modern pair | Modern pair with extra support | Restricted modern subset |
|---|---:|---:|---:|---:|---:|---:|
| Colombian, Mexican ancestry, Peruvian and Puerto Rican cohorts | 347 | 56 | 7 | 99 | 30 | 23 |
| Spain | 107 | 13 | 0 | 19 | 5 | 3 |
| Tuscany | 107 | 0 | 0 | 3 | 2 | 0 |
| Seven control cohorts | 657 | 9 | 3 | 10 | 0 | 0 |

**The pilot and medieval search.** In [18 selected pilot intervals](outputs/pilot_tarrega.tsv), observed Tàrrega alleles disagreed with the modern sample less often inside the interval than elsewhere on the chromosome. The direction held in 17 of 18 when restricted to transversions, a class of changes less susceptible to common ancient DNA damage. Six pilot intervals reappeared for the same pair in the [88 final medieval calls](outputs/module1_1000g_medieval_segments.tsv). None of those six passed the additional reference check. The Colombian sample HG01351 and burial ROQ4 illustrate the distinction. Their chromosome 1 interval measured 17.41 centimorgans (cM) in the pilot and 17.747 cM in the final scan. The pilot mismatch ratios were 0.724 overall and 0.735 on transversions. This is evidence about one pair. The pilot did not validate the 30 people in the modern search.

Across the four Latin American cohorts the mean length called per participant per medieval reference was 0.101 cM for Tàrrega and 0.032 cM for Erfurt. [Each cohort and Spain](outputs/module1_1000g_pop_summary.tsv) showed the same direction. The separate [nine-region search](outputs/module1_1000g_9hub_carriers.tsv) returned one Tuscan match on chromosome 18. The small, related medieval samples and differences in their data quality limit comparisons between sites.

**The modern search.** Of [177 scored pairs and intervals](outputs/module2_1000g_modern_jew_segments.tsv), 43 passed the study's filter. Exactly the same 43 had at least two counted references. The rarity and enrichment rules excluded no further rows. Only nine of the 30 Latin American participants had a qualifying interval with two compatible modern references. The other 21 depended on compatibility with imputed medieval data. Even the nine could qualify without a second fully scored pair.

The 30 participants had [32 flagged regions](outputs/module2_1000g_modern_distinct_loci.tsv) after overlapping calls within each person were combined. Sixteen matched both sets of references used to distinguish historical sources. One set included Sephardic and North African Jewish samples and Tàrrega, the other Ashkenazi samples and Erfurt. Eight regions carried only the first label and eight only the second. This overlap limits attempts to assign a historical source from the reference groups alone.

**The second array cohort.** The [GSE21248 comparison](outputs/module4_gse21248_sample_summary.tsv) used 216,679 aligned markers and 500 of the original controls. One of 100 participants had 22 reported loci across 16 chromosomes. Its exclusion left 10 of 99 participants and 4 of 500 controls in the restricted modern subset. Adding medieval searches raised these counts to **11 of 99 and 5 of 500**. The broader modern filter alone yielded 12 of 99 and 6 of 500, illustrating the sensitivity of the earlier zero to the marker set and rules. Across both datasets seven Latin American participants had flags on two chromosomes. Neither this pattern nor the outlier's higher count supplied a known migration date or a documented ancestry standard.

## Why the historical inference failed

1. **The production method departed from the plan.** The phased pilot produced uneven results across cohorts. The cause remained unresolved. The production scans allowed one opposite homozygote in an unphased interval of at least 5 cM. At successive heterozygous sites, different copies of the same person's chromosome can then supply the compatible allele. Minimum densities fell from the planned 150 or 50 markers per cM to 80, 25 and 18 in modules 1, 2 and 4. The score used European and pooled frequencies in place of the planned comparison with each target population. The planned Roma comparison has no reported result.
2. **The additional references could qualify on weaker evidence.** In module 2 an extra modern reference needed 100 observed markers and a medieval one needed 80, each with at most one opposite homozygote. This established neither independent lineages nor a common inherited copy. The [medieval imputation panel](../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) included the modern targets among 2,504 possible donors. No leave-target-out run measured the effect. The raw pilot check reused sites involved in discovery.
3. **Selection and evaluation shared controls.** Several of the seven control cohorts contributed to the filter. Zero of 657 describes this run. It supplies no independent false-positive rate, and the controls do not match the targets for local Iberian ancestry. The draft's 4.34-fold estimate divided counts by European ancestry estimated from chromosomes 1 and 2. That adjustment cannot identify the ancestry of a particular interval. The unscaled comparison with Spain in the [original tests](retired/outputs/statistical_tests_summary.tsv) omitted Peru. With all four cohorts the restricted counts are 23 of 347 versus 3 of 107 (descriptive one-sided Fisher test, *p* = 0.100).
4. **The draft misreported thresholds and lengths.** It specified a log-likelihood ratio of 14 for intervals of at least 8 cM. The code admitted scores from 10 and recorded the stricter result separately. Only 23 of 77 modern intervals of that length met the stricter rule. The [old catalog](retired/outputs/jewish_specific_loci_catalog.tsv) combined one match's coordinates and score with the longest length in its overlapping group. In 27 of 89 rows the length differs from that of the reported pair. For example, a 6.916 cM match for HG01550 acquired 10.847 cM from a different match that failed the filter. Use the individual calls and their own coordinates.

## The archaeological search

The [Allen Ancient DNA Resource screen](outputs/module3_aadr_post1350_f4_and_ibd.tsv) contained 234 comparison records. The selection code matched the word fragment `colonial` inside `Panama_PreColonial`, including eight such records, five dated before 1300 CE. The original group names are retained for audit. The sample cannot stand for a uniformly post-1300 or colonial population.

The genome-wide allele-sharing statistic *f*₄ compared each record with Yoruba, a pooled Basque and Spanish reference, and a medieval group. On transversions the largest positive standardized score was +1.20 for the Erfurt comparison and +1.59 for the Tàrrega comparison. Neither reached +3. The sliding scan returned 9,850 overlapping 10 cM windows, including 1,286 among 57 English controls. Such frequent windows provide weak evidence for a specific family link. Sensitivity to a small ancestry contribution remains unknown.

A separate [lineage comparison](outputs/medieval_lineage_labels.tsv) found no exact Y-chromosome label match to the 11 medieval records with Y labels and no exact mitochondrial match to the 26 with mitochondrial labels after excluding common coarse labels. The exploratory tree lookup combined [different Y and mitochondrial parents for the same letters](outputs/lineage_tree_keys.tsv). Its [11 reported nested matches](outputs/y_projection_diagnostic.tsv) include Y branch R above J. We discard that list as evidence for kinship. A shared upstream label alone would supply no date.

## What the toolkit checks added

These were exploratory follow-ups. The [portable Jewish panel](outputs/loci_summary.tsv) contained 139 measured pair intervals and one three-person overlap. Both endpoints were available for 122 pair intervals in each follow-up. The first scripts looked for a missing `summary` field. All 684 archaeological triples recorded this error and all 14,930 modern triples had [empty toolkit score fields](outputs/initial_copy_checks.tsv). Module 7 read the per-interval `checks` results for the archaeological triples and a selected modern subset. Missing scores provide no evidence either way.

**Genome-wide kinship.** Adaptive Kinship compared the 234 records with a reference set of 38 Erfurt records and seven from Tàrrega. Several reference records represent repeat assays. Of [38,781 possible pairs](outputs/adaptive_summary.tsv) across the entire panel, 38,304 were scored and 477 were unscored. The 10,530 possible comparisons between sets yielded no [genome-wide or segment flag](outputs/adaptive_screen.tsv). Of the 69 such pairs [examined further](outputs/adaptive_routed.tsv), none had joint support or a stability vote. The 14 flags elsewhere in the panel and 15 identity checks do not connect the two sets.

**Sharing with a medieval pair.** Among the [684 archaeological triples](outputs/post1300_jewish_loci_copies_verified.tsv) with reduced mismatch to both members of a pair, 516 lay outside masked regions. Five favored one shared copy on both transitions and transversions. None retained that preference in both classes after each quarter of the interval was omitted in turn.

For modern participants, [50 coordinate overlaps in 29 people](outputs/catalog_overlap_single_copy_audit.tsv) failed to support sharing with the particular linked pair at those coordinates. A separate search across the available medieval intervals produced [896 preliminary triples](outputs/dual_carrier_1000g_cohort_summary.tsv), including hits in 80 of 107 Tuscans. Restricting the analysis by genomic region, marker spacing, score and background frequency brought 11 triples to the [observed-allele check](outputs/modern_1copy_forensic_raw_audit.tsv).

Six of those 11 favored a common copy over the alternatives tested, both overall and on transversions. Each of the six modern participants ranked first among 1,218 for the lowest average mismatch ratio to the two ancient samples in that region. The regions had already been selected for compatibility, so the ranks describe the leads without providing independent significance tests.

The study's model retained both modern alleles and used one observed allele per ancient sample. It tested opposite copies in each ancient person and left the corresponding alternative in the modern person untested. The toolkit check sampled one modern allele at each marker 20 times. The last column counts draws favoring common sharing on both transitions and transversions. These are repeated draws from the same data.

| Modern sample | Chromosome | Medieval pair | Core length (cM) | Favorable draws |
|---|---:|---|---:|---:|
| HG01174, Puerto Rico | 1 | ROQ13 and ROQ2 | 4.41 | 5/20 |
| HG01070, Puerto Rico | 1 | ROQ13 and ROQ2 | 4.19 | 10/20 |
| HG01566, Peru | 5 | I13864 and I14738 | 6.27 | 15/20 |
| NA19746, Mexican ancestry | 6 | I13863 and I13864 | 5.32 | 4/20 |
| HG01626, Spain | 16 | I14852 and ROQ7 | 4.98 | 0/20 |
| HG00181, Finland, control | 21 | I14741 and I14847 | 7.56 | 0/20 |

The two Puerto Rican results involve the same related Tàrrega pair. A Finnish control also passed the mixed-data comparison. Conversely, the 9.93 cM chromosome 3 result for HG01991 lost support against an alternative copy assignment with observed ancient alleles. The [additional Behar screen](outputs/modern_1copy_behar2013_carriers.tsv) found no fourth participant free of conflicts at the tested markers. These results leave the shared copy unresolved.

## The most informative overlap

Three Latin American samples had overlapping medieval and modern calls after filtering. On chromosome 2, Puerto Rican sample HG01191 matched Tàrrega burial ROQ2 over 5.079 cM and modern references Morocco_Jew_14 and ItalyJew7 over 5.283 and 6.688 cM. An [earlier comparison](../medieval_jewish_kinship/outputs/stage4g_top_med_sephardic_segments.tsv) also matched ROQ2 to each of these modern references over 9.267 and 10.503 cM. The five calls overlap at **237,577,306–240,217,116 base pairs on GRCh37**. A [second method](../medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/diaspora_ibd_top_tracts.tsv) recovered 9.564 cM for ROQ2 and ItalyJew7 using shared input data.

That gives five of six possible pairs. The comparison between the two modern references is missing, and the network overlap check tested a different pair from Erfurt. In Peru, HG01979 also matched ROQ2 and sephardic6tur on chromosome 3, where the [two references matched each other](outputs/stage4g_chr3.tsv). In Colombia, HG01136 matched ROQ3 and sephardic10tur on chromosome 7. These observations motivate the [toolkit proposal](TOOLKIT_IDEA.md) to distinguish a common inherited copy from different pairwise matches across the same region. The proposal is separate from the closed study.

## Checking the record

Run `python3 -B converso_ibd_discovery/verify.py` from the repository root. It checks the [saved records](outputs/README.md), counts, interval joins and archive checksums without the working directories. The checks establish what the analyses reported and where their claims exceeded the evidence. No genomes were rescored for this closeout.
