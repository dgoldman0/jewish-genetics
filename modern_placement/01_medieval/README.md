# Predicting medieval matches on withheld chromosomes

Could the relationships among medieval people help predict whom a modern participant matches on other chromosomes? **The network model scored slightly worse than a model using medieval group membership in both directions of the test.** On individual chromosomes the network identified specific intervals worth checking. Nineteen of the 148 participants in Jewish panels had candidate matches overlapping a segment shared by a medieval pair.

[Explore the public profiles](figures/explorer.html) · [Registered design](DESIGN.md) · [Source records](outputs/inputs.tsv) · [Decision criteria](outputs/decision.tsv)

## What the panel covers

The [original modern comparison](../../medieval_tsarfat/02_diaspora_ibd_and_european_source/README.md) searched 325 people in the public Behar panel against seven people buried at Tàrrega and 24 at Erfurt. It reported 826 candidate autosomal segments of at least eight centimorgans (cM), a measure of genetic length. Here each person enters the denominator once, including people with no reported segment.

| Modern series | People | Any match | Tàrrega | Erfurt | Both sites | Both chromosome sets |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 13 Jewish panels | 148 | 84 | 48 | 74 | 38 | 58 |
| 8 comparison panels | 177 | 24 | 10 | 16 | 2 | 2 |

The [coverage table](outputs/coverage.tsv) breaks down these counts by modern panel. The 794 calls in Jewish panels reduce to 772 distinct combinations of modern person, medieval person and chromosome. The comparison panels have 32 calls and 32 such combinations. Detection varies with the number of people sampled, DNA coverage, assay and background relatedness. Zero detected segments leave historical affinity unresolved.

The [medieval records](outputs/recipients.tsv) retain dates, capture technology, read damage, mitochondrial matching intervals and available X chromosome contamination estimates. The public source studies used the GRCh37 reference genome. Tàrrega combines capture and shotgun reads. Erfurt includes 20 people with 1240k capture alone and four with combined 1240k and Twist capture. The combined record for the woman from grave 41 replaces the duplicate 1240k row. The date ranges reproduce the archived metadata. A cemetery date range gives no exact death date.

## What the network contributed

For each participant with a withheld match, the models predicted which of the 31 medieval people it involved. The pooled model used frequencies among the other participants in the same series. The panel model gave more weight to participants in the same modern panel. The group model used the participant’s training matches to favor other members of the same medieval groups. For example, a match to ROQ7 favored the western group at Tàrrega. The network model also gave greater weight to people who shared long segments with ROQ7, including I14852 at Erfurt.

The test used odd chromosomes to predict even chromosomes and then exchanged the sets. Each fit used only the training half to count modern matches and build the medieval network. The five medieval group labels came from the earlier studies and stayed fixed. Among 465 medieval pairs, 223 had a qualifying phased segment on odd chromosomes and 206 on even chromosomes. Each participant contributed their average prediction loss in bits. **Lower is better.** The gain is the group loss minus the network loss.

| Withheld chromosomes | People scored | Events | Pooled | Panel | Group | Network | Gain in bits | Shuffle tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Even | 68 | 397 | 4.939 | 5.022 | 5.031 | 5.042 | −0.0105 | 0.289 |
| Odd | 74 | 375 | 4.959 | 4.977 | 4.970 | 4.980 | −0.0092 | 0.810 |

Only the 58 people with matches on both chromosome sets could contribute a difference between the two individual models. With no training match the group and network models both return the panel prediction. The pooled model had the lowest loss in both directions. This comparison concerns the recipient of a detected match. It leaves open whether panel membership predicts the probability or amount of sharing.

The descriptive 95% intervals for gain were −0.0204 to −0.0006 bits and −0.0197 to +0.0007 bits, respectively. These resample scored people within panels and hold predictions fixed. The shuffle instead asks how often rearranging the network among people in the same medieval group gives at least as much gain. The primary result missed the registered 0.05 threshold. The two directions reuse participants. Among the 177 controls, two had matches on both halves.

Removing one member of each of six related pairs left the gains negative in both directions. So did removing the Tàrrega–Erfurt pair, restricting the test to Erfurt 1240k capture, or retaining only calls with positive additional transversion evidence. At a 12 cM minimum the gain changed sign between directions. The [complete scores](outputs/scores.tsv) include all checks and controls. The [participant losses](outputs/participant_losses.tsv) preserve the denominators for the primary comparison.

## A shared interval across two towns

The [kinship study](../../medieval_jewish_kinship/README.md) identified a close relationship between ROQ7, a man buried in the July 1348 massacre grave at Tàrrega, and I14852, a woman buried individually in Erfurt’s Jewish cemetery. Three participants in Jewish panels had candidate matches to both people. For one of the three, Eastern Ashkenazi profile 46, the two matches and the medieval pair’s segment overlap on chromosome 12.

![The three candidate segments on chromosome 12 overlap by 8.645 centimorgans.](figures/chromosome12.svg)

The common interval runs from 106.803 to 115.448 cM, corresponding to positions 93,534,451–98,778,436 on GRCh37. Both the original phased search and the refined unphased search cover it for the medieval pair. Across the **full 15.871 cM** of the modern match to ROQ7, profile 46 exceeded its peers in allele agreement by 10.4 percentage points at 42 additional transversion markers. The modern match to I14852 lacks that check. The illustration was chosen after inspection. The overlap defines a region in which to test whether all three carried the same inherited copy. That question and the direction of descent remain open.

The [six-pair comparison](outputs/pairs.tsv) found [24 common intervals](outputs/overlaps.tsv) in 19 people across the Jewish panels. Fifteen of the 24 involve the two first-degree Erfurt pairs. The comparison panels yielded none, with few opportunities because of their lower detection counts. No enrichment test was registered for these overlaps. Multiple relatives can carry one inherited segment, and entries from the same participant can be correlated.

## Limits of the evidence

The original caller used target-group allele frequencies. Its correlation of allele frequencies between the Erfurt core and 27 modern Ashkenazi participants was 0.911606 against a target of 0.96. Two European control calls reached 12 cM. This is an internal check of previously selected candidates. The labels and ascertainment of the original search limit interpretation beyond these panels.

The phased search covered all 465 pairs under one protocol. The refined unphased analysis supplies tract coordinates for four of the six selected pairs, including ROQ7 and I14852. The two first-degree pairs use phased intervals. The prediction test therefore evaluates a particular way of weighting a uniformly measured network. The complete refined network by chromosome remains to be tested.

The [additional marker study](../../jewish_founder_populations/02_medieval_networks/README.md) measured agreement relative to peer allele frequencies outside the original detection markers for 802 of 826 calls. All 24 remaining calls involve I14852. Transversions provide a check less sensitive to common damage patterns. A positive difference on these markers measures support within a detected interval. It does not independently replicate the segment search. Linkage, imputation and shared founders limit independence.

## Reproduction

Run from this directory with Python 3.10 or newer and NumPy. The offline audit uses the frozen table of public roster indices and needs no genotype files.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py
```

The full rebuild additionally requires the checksum-matched Behar 2013 public sample file named in [the register](outputs/inputs.tsv). Set `FAM` to that file. The production run used one low-priority worker on GEEKOM and took 0.51 seconds with about 48 MiB peak resident memory. All inputs were already available.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B run.py --fam "$FAM"
python3 -B figures.py
python3 -B verify.py --fam "$FAM"
```

The [call index](outputs/call_index.tsv) uses one-based data rows of the original segment table and zero-based participant indices from the public roster. The [panel profiles](outputs/panel_profiles.tsv) and [individual profiles](outputs/person_profiles.tsv) give total cM divided by all possible pairs within each row. Individual peer rates exclude the focal participant. The columns `advantage` and `tv_advantage` give mean differences in agreement as proportions across measured markers and transversions, respectively. Repeated markers can contribute to several calls. The value `NA` denotes missing evidence or an inapplicable score.

The audit checks all source table hashes, individual dates and assays against the archived records, all 651 combinations of medieval person and modern panel, all 465 medieval pair totals and the 802 available marker joins. It reconstructs the benchmark, recalculates the primary participant losses by direct summation, checks common coordinates and reproduces the figures. The optional sample file also reconstructs the public index. To replay after upstream tables change, use their versions from the source revision recorded in the design in a separate checkout.
