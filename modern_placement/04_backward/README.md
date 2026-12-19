# How far back can we follow a modern pair?

**A modern pair can lead us to a burial that helps find a second, earlier match.** Across the wider sample, the more recent burial more than doubled the rate at which an earlier candidate passed two additional DNA checks. When we restricted that comparison to paths involving the medieval Jewish cemeteries, five of 1,044 comparisons passed. Replacing the matched burial with another from the same site often gave a similar result in that small subset.

The most informative finding for Jewish population history comes one step earlier. We selected chromosome stretches from modern Ashkenazi pairs without using medieval matches to choose them. Those stretches led back to Erfurt more often than we would expect from the other German burials we could compare. The comparison is small and sensitive to which people we include.

## Starting from modern pairs

The [first backward search](../02_snowball/README.md) had 59 starting intervals from selected modern pairs and groups. Here the modern genomes determined where to look across all 22 autosomes. This allowed us to find intervals for which no medieval discovery had suggested a search. The 1,449 people on the Behar array include Jewish samples, comparison populations and people with limited source labels. The 467 people on the Bray array come from an Ashkenazi sample. The [previous forward search](../03_blind/README.md) had already used both panels.

We considered all 1,834,570 pairs and removed eight likely close pairs. For each remaining pair we looked for stretches of 12 centimorgans, a measure of genetic length, with support in both halves. We found [64,309 matches between a pair and a window](outputs/modern.tsv). Neighboring windows overlap. Keeping separate stretches for each pair left 41,315 candidates. To keep common stretches from dominating the historical search, we sampled up to two pairs at each location in each of seven array and population categories.

We fixed the [5,120 selected starts](outputs/seeds.tsv) before testing historical DNA. They involved 1,442 modern people. Of these starts, 713 lay entirely outside the intervals from the last two placement searches. This selection gives many regions a chance to enter the experiment. It cannot tell us what fraction of a community carries a given segment.

The two arrays covered different markers. Across arrays only 408 of 813 windows had enough markers to attempt a match. In the [simulation](outputs/implants.tsv) we imposed one shared allele at each called position in eligible windows. The method recovered 384 of 512 examples across arrays, compared with 510 within Behar and 500 within Bray. This is an idealized signal. Real copies can have shorter boundaries, and the arrays do not reveal which alleles travel together on one chromosome.

## Following the first match backward

If either modern partner has two copies of one allele, we can infer what a shared copy would carry there, provided the other person is compatible. We compared those predictions with directly observed alleles in [5,137 historical individuals](outputs/quality.tsv). We adapted the [cross-site kinship method](../../medieval_jewish_kinship/README.md) to a local comparison between an inferred sequence and a burial. We adjusted for the background frequencies on both sides, scored only measured positions and looked for agreement on both halves, including at transversions, which are less susceptible to ancient DNA damage. A two-state model then assessed the evidence for a stretch of reduced mismatch.

Sparse data still limit what we can see on a particular chromosome. At fewer than 200,000 typed markers on the historical reference panel, just 2.9% of [comparisons](outputs/historical_groups.tsv) had enough observations on both halves. At 600,000 markers or more, 94.7% did. When we [simulated sharing](outputs/power.tsv) by replacing half the observed alleles on average with the proposed allele, we recovered 255 of 1,226 assessable examples in the lowest coverage group and 29,887 of 38,751 in the highest. A negative result for a sparse burial carries little weight.

The full search gave 14,168 first matches. To test whether agreement in one half predicted agreement in the other, we reassigned the second half among historical people from the same country, period, laboratory method and coverage category. The [primary comparison](outputs/recurrence.tsv) included 4,713 people with enough peers. The 999 reassignments gave an average of 7,628 matches against **13,559 observed** (one-sided p = 0.001). Counting overlapping matches only once per historical person left 11,625 observed stretches. The excess persisted when we omitted each chromosome in turn.

| Mean historical date | Observed matches | Mean after reassignment |
|---|---:|---:|
| 1400–1850 CE | 266 | 234.5 |
| 851–1399 CE | 1,863 | 1,501.5 |
| 501–850 CE | 9,950 | 4,594.8 |
| 500 BCE–500 CE | 1,480 | 1,297.2 |

Most of the excess came from early medieval Hungary and Austria. Many matches involved modern comparison samples with Buryat and Yakut labels. The [panel counts](outputs/panel_counts.tsv) preserve the source spellings, including capitalization differences that can separate two labels for the same population. This concentration illustrates how strongly population history can affect the search. The pooled excess gives no estimate of Jewish ancestry.

After [excluding Hungary and Austria](outputs/sensitivity.tsv) we still saw 3,573 matches against 3,139 expected. Requiring comparisons within the same locality also retained an overall excess. For the oldest period that stricter comparison gave 757 against 727 (p = 0.128). The between-array searches gave 63 against 59 in the original comparison (p = 0.323). Each restriction changes who can contribute.

## The return to Erfurt

Among the 1,574 starts from pairs of modern Bray participants, the search yielded [73 matches involving 18 people at Erfurt and seven involving four people at Tàrrega](outputs/contacts.tsv). The two eligible Norwich records offered only 571 testable comparisons across all starts and produced no matches. The other Norwich records failed quality checks.

For an [exploratory comparison](SENSITIVITY.md), we matched 12 Erfurt people to 12 others from Schleswig and Dunum in the same 851–1399 CE date band, laboratory category and bands of 100,000 typed markers. Erfurt had **33 matches in 16,657 testable comparisons**. The other two sites had five in 17,752. Weighting the comparison rates to the Erfurt coverage distribution gave 3.2 expected matches. Reassigning people within the matched groups gave p = 0.0298. The [leave-one-person-out results](outputs/erfurt.tsv) ranged from p = 0.0156 to 0.0768.

The modern search thus returned to a particular medieval community without using its location or DNA to choose the intervals. The comparison still confounds community, site and regional history. The Bray array also retains the [earlier calibration concern](../../jewish_founder_populations/01_founder_ancestry/README.md). Tàrrega has a distinct laboratory category and lacks an equivalent matched comparison here.

## What the second burial adds

We let each qualifying historical match supply observations on the same stretch at positions absent from both modern arrays. We then searched earlier date bands, including people whose DNA showed some agreement with the modern pair on both halves and fell short of the original threshold. We required agreement between the two burials at these additional positions, including transversions, positive evidence in both halves and support from the two-state model. We stopped at the second burial. Date bands use mean dates. Individual ranges can overlap.

Of [159,900 possible paths](outputs/links.tsv), 157,868 had enough markers and [15,127 passed](outputs/routes.tsv). Of those, 6,337 returned to someone who had already passed the original screen. The other 8,790 paths added 5,046 distinct combinations of a modern start and an earlier person, involving 947 earlier people. A single modern pair can lead to the same earlier burial through several more recent people.

For a [follow-up comparison](WITHIN_SITE.md), we kept the modern interval and the earlier candidate fixed and substituted a contemporary from the more recent burial's site. We repeated this 39 times, preserving assay and coverage class. We compared the two extra-marker scores before the subsequent half and model checks. Among 83,891 assessable comparisons with a previously subthreshold candidate, 4,445 passed (5.30%). The reassigned mean was 2.47%, with a range of 2.17–2.90%.

![Pass rates using matched and reassigned burials](figures/intermediate.svg)

The [gain](outputs/exchange_summary.tsv) extended to the Bray pairs, at 1.38% against 0.60%. Modern pairs from the out-of-region comparison group also showed a gain. This test detects wider population connections. In the subset involving the Jewish cemeteries, 12 of 39 reassignments reached or exceeded the observed rate. No Tàrrega intermediate had enough peers at its own site under these criteria. Geographic structure, family clusters within cemeteries and correlation between nearby markers can all contribute to the wider result.

## Two examples of what a path means

The [17 paths involving the Jewish cemeteries](outputs/focal_paths.tsv) all pass through Erfurt or Tàrrega. Thirteen reached earlier candidates who missed the original cutoff. Only five of those thirteen had enough comparison burials for the original intermediate-person ranking.

One Bray pair led to the woman recorded as I14736 at Erfurt and then to a person buried in Osijek, Croatia, dated 200–300 CE. The two burials had 519 additional observations in common on chromosome 1, including 93 transversions. Of 21 eligible intermediate records including I14736, only she reached both observed scores. This is a rank within a small comparison selected from many searches. It gives us a location to investigate and leaves a gap of roughly a millennium in the record.

Another Bray pair led to the Tàrrega woman recorded as ROQ5 on chromosome 16. The stretch covered the [earlier window](../03_blind/README.md) associated with the original Tàrrega–Erfurt relatives. Two different Bray participants had matched that window. When we compared all four modern people, they had [opposite homozygotes at 35 of 210 positions](outputs/overlap.tsv). A single chromosome copy shared intact by all four is difficult to reconcile with those disagreements.

**The method can now nominate older stretches that a direct modern search would miss.** The evidence for placement is strongest at the level of repeated matches to a sampled community. The same stretch can recur in different groups for different reasons. Following it backward gives us specific tests of those alternatives. It leaves individual descent, religious identity, conversion and migration routes unresolved.

[Registered design](DESIGN.md) · [Reproduction and evidence guide](REPRODUCE.md) · [All candidate paths](outputs/paths.tsv) · [Return to the placement overview](../README.md)
