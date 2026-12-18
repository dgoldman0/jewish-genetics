# Tàrrega and the Jewish communities of the Mediterranean

One person buried at Tàrrega, ROQ5, accounts for five of the seven long DNA segments shared between the western group and the Moroccan Jewish sample. She was buried in grave 164 with three other members of that group and two people assigned to the Iberian group. The Moroccan comparison changes direction when we leave her out. The Italian and European Sephardic samples each include one person with a comparable influence.

**Both Tàrrega groups share candidate segments with all five Jewish panels. None of the regional preferences survives the full set of checks.** The seven people buried in July 1348 give us evidence about individuals in one Catalan community. The data leave open which families moved to North Africa or the eastern Mediterranean, and when.

## How much does one person change the result?

We compared ROQ1, ROQ4, ROQ5 and ROQ7 with ROQ2, ROQ3 and ROQ13. The labels *western* and *Iberian* describe earlier genetic comparisons within Tàrrega. They leave birthplace open. Each entry below gives the mean total length of segments inferred to be identical by descent per medieval–modern pair, in centimorgans (cM). The difference subtracts the Iberian mean from the western mean. Every person contributes to the denominator, including those with no detected segment.

| Modern Jewish sample | People | Western, ≥8 cM | Iberian, ≥8 cM | Difference, ≥8 cM | Difference, ≥12 cM |
|---|---:|---:|---:|---:|---:|
| Moroccan | 15 | 1.20 | 0.62 | +0.58 | +0.20 |
| Algerian, Libyan and Tunisian | 17 | 0.94 | 0.86 | +0.08 | +0.31 |
| Italian | 10 | 1.25 | 2.22 | −0.97 | −0.67 |
| European Sephardic | 9 | 0.80 | 1.69 | −0.89 | 0.00 |
| Turkish Sephardic | 10 | 1.82 | 1.47 | +0.35 | −0.02 |

The original European Sephardic panel contains eight records coded for Bulgaria and a ninth with the code `bel`. Its [public sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM536655) gives Europe as the region. The table and figure retain all nine people. The [follow-up study](../04_sepharad_segments/README.md) uses the eight Bulgarian-coded samples for geographic comparisons and checks the candidate segments against observed DNA.

![Differences in mean segment length at the 8 cM threshold, with each person or chromosome omitted in turn](figures/sharing.png)

The diamonds give the full comparisons. Dots on opposite sides of zero show where one omission changes the direction. Identical values overlap. The dots describe sensitivity to the sample composition. They carry no confidence level.

**Morocco.** Five of 15 people share at least one qualifying segment with the four western individuals, and three of 15 with the three Iberian individuals. The earlier count of six includes a fifth medieval person, I14852, buried at Erfurt. Removing ROQ5 reduces the western mean from 1.20 to 0.43 cM per pair. The Iberian mean remains 0.62. Removing either member of the related pair ROQ2 and ROQ13 leaves the original direction intact. Removing both ROQ5 and ROQ1, who share a mitochondrial lineage, leaves a difference of just +0.025 cM per pair.

**Italy and the European Sephardic sample.** The excess on the Iberian side survives every individual medieval omission at 8 cM. In the Italian panel one modern person accounts for four of six Iberian segments. Removing that person moves the difference from −0.97 to +0.15 cM per pair. In the European Sephardic panel one person accounts for three of five Iberian segments. The difference moves from −0.89 to +0.11. In the remaining Maghrebi panel the small excess changes sign under each class of omission. The Turkish comparison changes sign at 12 cM.

**Regional variation.** We assigned four of the seven people to the western group in all 35 possible ways, preserving each person's data across the five panels. At 8 cM the observed differences span 1.55 cM per pair. Of the 35 assignments, 29 give at least that much regional variation. At 12 cM the count is 20 of 35. Kinship, differential coverage and the prior selection of groups make these descriptive comparisons. The present results leave ample room for the regional histories documented in [North African Jewish populations](https://pubmed.ncbi.nlm.nih.gov/22869716/) and [Bulgarian and Turkish Sephardim](https://www.nature.com/articles/s41431-019-0542-y).

## What the data can distinguish

The [earlier segment analysis](../../medieval_tsarfat/02_diaspora_ibd_and_european_source/DESIGN.md) used 94,891 markers after pruning correlated sites. It missed two prespecified checks. The frequency correlation between 12 Erfurt-ME genomes and 27 modern Ashkenazi comparators was 0.912 against a target above 0.96. The higher correlation of 0.969 pools all 31 medieval and 325 modern people. The European controls include two segments above the 12 cM ceiling, one in a Spanish and one in a Lithuanian participant. The Spanish observation alone breaches the original rule. Control segments can represent either measurement error or genuine sharing. These findings keep the segment evidence exploratory.

The pooled-frequency analysis preserves the direction of all five 8 cM differences. In a separate check, the unimputed frequency statistic f₄(Yoruba, modern panel, Iberian Tàrrega, western Tàrrega) has the same sign convention. Across the five panels its largest absolute Z score is 1.67 on 144,955 markers and 0.26 on 25,563 transversions. For Morocco the scores are +0.76 and −0.13. These data provide little independent support for a regional preference. A frequency statistic cannot authenticate a particular inferred segment. We lack a corresponding set of transversion-only segment calls.

[Published archaeological and sequencing records](https://www.mdpi.com/2073-4425/17/3/358) place all seven individuals in the 1348 mass graves and document the exclusion of ROQ8 for contamination. The [read audit](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md) combined available capture and shotgun reads on the GRCh37 reference with decoys and masked five bases at each end. First-base cytosine deamination ranges from 7.07% to 14.01% in these seven samples. Estimated autosomal depth ranges from 0.034× to 0.489×. The [burial table](outputs/burials.tsv) retains these differences. It separately counts distinct positions carrying derived reads and no ancestral reads at the indicated broad paternal branches. Several marker names can refer to one position. The published finer branches come from the source analysis.

## Reproduction

The [registered design](../PLAN.md) identifies the comparisons known before this study. The [input manifest](outputs/inputs.tsv) records source accessions and SHA-256 checksums. From this directory run `python analyze.py`, `python figure.py` and `python verify.py`. Only the figure requires Matplotlib. The verifier works from the tracked tables, reconstructs all 826 primary calls in aggregate against the original person-level summaries, and checks the group assignments independently from rounded means.

The [group totals](outputs/sharing.tsv) and [contrasts](outputs/contrasts.tsv) include all 21 comparison panels. The [omissions](outputs/omissions.tsv) give identical zero-segment omissions once with their multiplicity. The [assignments](outputs/reassignments.tsv), [tail counts](outputs/tails.tsv), [calibration](outputs/calibration.tsv) and [decision table](outputs/checks.tsv) retain the individual checks. Pooled frequencies are available as rounded group means only.
