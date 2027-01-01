# Study 13 · How far back can we trace the patterns seen in medieval Jewish burials?

**Evidence review, 1 January 2027.** The 43 people from Erfurt, Tàrrega and Norwich have a higher rate of selected African-enriched alleles than the medieval northwestern European comparison group. The Italian samples also show a rise between pre-Roman and Imperial times. Can we identify particular genetic patterns in the medieval Jewish sample that first appear in Europe during that rise?

For the seven qualifying patterns enriched in both Maghreb and sub-Saharan samples, **every one already has a European comparison before 100 BCE**. The proposed later arrivals all came from estimates for the group in which no medieval Jewish individual reached the study's carrier threshold. The Italian comparison is still relevant to how common these alleles became. The present evidence leaves open when and through which communities the medieval families acquired them.

This review supersedes the interpretation of the timing, assay and validation results in the [original report](ORIGINAL.md). It rechecks the [archived outputs](outputs/) from revision `730a36e` under the [written design](DESIGN.md). The statistical models and their original inputs have not been refitted.

## Who carries a pattern?

A haplotype is a sequence of alleles on one chromosome copy. With incomplete observations, several sequences may be plausible. The two-copy model estimates both a frequency in the group and the probability that a particular person carries at least one copy. Small probabilities spread over many people can yield a nonzero frequency even when we cannot identify a single likely carrier.

Experiment 2A requires at least one of the 43 people to have a carrier probability of 0.50 or greater. The [original program](run_pattern_em_biographies.py#L2416) also exported any fitted group frequency of at least 0.015. For example, the chromosome 1 pattern `rcl_5a8dbeef2c50caaa:h1` in region P06 has a fitted frequency of 0.01536 and zero qualifying people. It remains a lead for follow-up. It supplies no identified medieval carrier.

| Selection in the original export | Rows | At least one qualifying person | Frequency only | Qualifying rows with a European comparison before 100 BCE |
|---|---:|---:|---:|---:|
| Shared Maghreb and sub-Saharan (`AFRO_MAGHREB`) | 23 | 7 | 16 | 7 |
| West, central or southern African (`SSA_WCS_SPEC`) | 14 | 9 | 5 | 9 |
| Broader sub-Saharan (`SSA_NON_MAGHREB_BROAD`) | 15 | 10 | 5 | 10 |
| Bronze and Iron Age Levant (`LEVANT_BA_IA_SPEC`) | 1 | 1 | 0 | 1 |
| **All exported rows** | **53** | **27** | **26** | **27** |

The [row-by-row review](review/biographies.tsv) preserves all [exported labels](outputs/exp2a_jewish_pattern_biographies.tsv). Selections overlap. The 53 rows describe 39 distinct fitted labels, of which 18 qualify. Counts of labels, people and independent families answer different questions. A label is local to this fit. Its reuse in a different fit needs an allele-by-allele comparison.

Of the 16 frequency-only rows in the first selection, eight have an earlier European comparison before 100 BCE. Two first meet the comparison rule in the Imperial period, three in Late Antiquity and two in medieval periods. One has no qualifying European comparison. These last eight account for the entire earlier claim of eight possible later arrivals. The [comparison rule](run_pattern_em_biographies.py#L669) takes the earliest available mean date among European samples outside the target group with probability at least 0.80 and at least one observed minor allele. Sampling, preservation and coverage all affect that date. It records an observation in Europe, leaving the place of origin and direction of transmission unresolved.

### Can the regional study identify the same pattern?

[Ancient DNA Study 73](https://github.com/dgoldman0/adna-cross-site-kinship/tree/main/73_regional_lineage_markers) fitted all 8,273 training people. Here the medieval exclusions left 8,267. We matched allele order and coding at each of the 39 labels and compared the fitted probabilities marker by marker. The largest absolute difference within a label had a median of 0.018 percentage points across labels and a maximum of 0.461. In the two clusters with a second rare state, the matching label was closer than its alternative in both directions. The [comparison by label](review/regional_fits.tsv) gives differences as proportions.

The regional record therefore helps interpret which variants recur at these loci. All 39 profiles differ numerically between fits. Preserve the individual assignments and dates from each analysis. Their shared markers and overlapping training samples preclude counting the regional fit as an independent test of medieval enrichment.

## What changes in the Mediterranean samples?

From 65,451 rare transversions, the study selected 1,741 markers enriched in both Maghreb and sub-Saharan samples and uncommon in several other groups. Transversions are base changes less susceptible to the common damage pattern in ancient DNA. A person contributes only where a call is available. The [observed rates](outputs/exp1b_allrare_control.tsv) count minor-allele equivalents per called position, with a heterozygote contributing one half.

| Sample | People | Minor-allele equivalents / calls | Rate |
|---|---:|---:|---:|
| Pre-Roman Italy | 228 | 763 / 226,790 | 0.336% |
| Imperial Italy | 87 | 531 / 98,660 | 0.538% |
| Late Antique Italy | 30 | 111 / 34,317 | 0.324% |
| Three medieval Jewish cemeteries | 43 | 245 / 39,716 | 0.617% |
| Erfurt capture subset of those 43 | 25 | 149 / 23,456 | 0.635% |
| Medieval northwestern European comparison | 250 | 330 / 260,459 | 0.127% |

The Imperial Italian sample approaches the medieval Jewish rate. The later Italian sample falls back near the earlier one. These samples differ in membership as well as date. The contrast is useful for testing how widely the selected alleles circulated around the Mediterranean. The percentages measure neither African ancestry nor the size of a migration.

There are **two sources of dependence** in this comparison. First, the study used 250 other northwestern Europeans to select rare markers. They yield 6 minor-allele equivalents in 275,063 calls and would make a particularly misleading baseline. The table uses the next 250 in panel order. Second, even those next 250 participated in earlier stages of model development. The size and direction of any resulting bias remain unknown.

## What the model recovers from sparse observations

The [individual profiles](outputs/exp1a_individual_em_profile.tsv) comprise 28 primary people from Erfurt, eleven from Tàrrega and four from Norwich. Five additional sparse Erfurt profiles are kept separate. In the [comparison of detection methods](outputs/exp1a_em_vs_binary_recovery.tsv), each hit is one person paired with one pattern. The model can assign probability to a partially observed pattern. The binary test requires direct observation of the specified combination.

| Shared Maghreb and sub-Saharan selection | Model hits at 0.50 | People with a model hit | Binary hits |
|---|---:|---:|---:|
| All 43 | 10 | 9 | 3 |
| Erfurt capture assays only, 25 | 6 | 5 | 2 |
| Those 25 plus all eleven Tàrrega samples | 8 | 7 | 2 |

The threefold difference in the Erfurt subset shows how the detection rule changes the count. Confirming that the additional hits are correct requires an independent observation. The last row is the original `Medieval_Jewish_AG_TW_36` group. Calling it capture-only obscures an important source difference.

[Pallarés-Viña and colleagues](https://www.mdpi.com/2073-4425/17/3/358) describe capture enrichment at Tàrrega. The [European Nucleotide Archive run table](review/PRJEB107193.tsv) lists both whole-genome and targeted capture runs for ten of the eleven people. For ROQ15 it lists only whole-genome run `ERR16914994`. The study assigns `TW_WGS` to all eleven. Seven profiles came through the shared bundle. ROQ1, ROQ10, ROQ11 and ROQ15 came from the supplementary call archive. The [inputs](outputs/inputs.tsv) identify those files, while the exact contribution from each run to each stored genotype still needs the extraction records.

## Which controls passed?

The [five archived checks](outputs/validation_gates.tsv) all report success under the implemented rules. The catalog and rare-marker count checks recover the specified inventory. Three checks need further interpretation.

* **Concordance.** All twelve anchors agree at the positions checked. Eleven reached the design's 200,000 shared positions. The least covered had 103,268. The implementation accepted a minimum of 100,000 on every anchor with eight reaching 200,000.
* **Masking.** After hiding half the calls, the median ratio to the full-data estimate was 1.0243 for fitted frequencies across 1,228 comparisons and zero for the binary statistic across 400. The carrier probability ratio of 0.9451 also lies inside the specified 0.85–1.15 range, although the [pass condition](run_pattern_em_biographies.py#L1912) omitted it. The denominators differ. This experiment tests random masking under the observed data conditions.
* **Separation of people.** The [overlap test](run_pattern_em_biographies.py#L1716) checked the filtered cohorts. The [marker selection](run_pattern_em_biographies.py#L439) used all 2,069 reference records, including primary targets I14739 and I14846. The principal component analysis excluded those two and used 2,067. The separate calibration and comparison groups have these roles in the pinned pattern catalog.

| Group in panel order | Catalog | Reference | Fit | Absent from registry | Total |
|---|---:|---:|---:|---:|---:|
| First 250, marker calibration | 150 | 44 | 32 | 24 | 250 |
| Next 250, comparison | 177 | 46 | 20 | 7 | 250 |

The [catalog training rows](run_pattern_em_biographies.py#L583) help fit the patterns. The reference rows help choose markers and estimate ancestry axes. A registry role alone does not establish participation in every calculation. The comparison group shares no recorded family unit with the calibration group or excluded medieval records. The registry cannot check relatives among unregistered people.

The [marker filter](run_pattern_em_biographies.py#L2139) assigns frequency zero to a group with no observations at a site. A marker can therefore appear rare in a comparison group simply because nobody was typed there. The released summaries lack the site-by-group counts needed to measure the effect. A future independent fit should first recover those counts, specify a common minimum number of calls, treat missing frequencies as unknown, and exclude targets, comparison people and their family units from the relevant fitting and selection stages. Report marker loss and changes on the same assessable sites.

## What the other timing tests can tell us

The [short-range test](outputs/exp2b_cis_coupling_clock.tsv) uses 136 selected haplotypes to predict a hidden marker. The longer-range test compares joint and independent likelihoods for just four chains over 1–2.5 centimorgans. Converting the difference to generations would require a model relating those two measurements.

Recent ancestry from a distinct source can concentrate markers on several chromosomes in the same people. In 34 better-covered individuals, the [test for that concentration](outputs/exp3b_cross_chrom_assortment.tsv) gives a one-sided probability of 0.035 for the shared marker set. Comparing people within their respective groups changes it to 0.084. In the simulation substituting chromosome burdens with probability 0.125 in a quarter of all 43 people, the same marker set detected the change in 25 of 50 trials. A weaker or more localized recent contribution remains possible.

Finally, 216 of 278 shared medieval regions allowed paired comparisons of short patterns, including 198 regions whose members were all medieval Jewish individuals. In the Maghreb sample, [patterns carried in those regions](outputs/exp3a_jewish_ibd_core_precursors.tsv) reached the confidence threshold 2.858% of the time against 1.109% for matched controls, a ratio of 2.58. In northwestern Europe the corresponding rates were 7.279% and 1.845%. The Maghreb excess over its own controls was therefore **3.685 percentage points smaller** than the northwestern European excess. On the [same comparison](outputs/exp3a_jewish_core_regional_contrasts.tsv), Roman and Late Antique Aegean–Anatolian samples were 1.394 points higher and Imperial Italy 0.539 points higher. These exploratory contrasts suggest where to test for closer affinities. They cannot establish a unique founder population.

## Reproduce the review

From this directory, use Python 3. The first two commands run offline. The third prints the row review without writing files. The last checks only metadata in the verified Tàrrega-inclusive bundle and the corresponding Pattern Atlas store. The [input manifest](outputs/inputs.tsv) gives both full digests.

```sh
python3 -BS verify.py
python3 -BS -m unittest test_review
python3 -BS review.py --emit
python3 -BS review.py --bundle "$BUNDLE" --store "$STORE"
```

The [review code](review.py) checks file digests, reconciles individual and aggregate counts, and compares the new table with the archived rows. The [ENA metadata query](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB107193&result=read_run&fields=run_accession,sample_alias,library_name,library_strategy&format=tsv) returned 22 run records on 1 January 2027. The saved 797-byte table has SHA-256 `f3a8717b10c7b333dd5a73ff91e2ced40ba462333b6a1c73a78f0e0f833c4447`. ROQ8 is present in the archive and outside the study roster. The [original figure](figures/pattern_em_biographies.pdf) retains the old selection and assay labels for historical comparison.
