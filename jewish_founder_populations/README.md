# The formation and expansion of Jewish founder populations

When members of two Jewish communities share a long stretch of DNA, how often do both people also match a medieval person across that stretch? Among 77 modern matches between Ashkenazi participants and Italian, Turkish or Moroccan Jews, **three pairs met this criterion at Erfurt**. All three involved Italian Jewish participants. Each pair matched a different burial.

| Erfurt burial | Common span | Additional markers typed in both modern people | Incompatible genotypes |
|---|---|---:|---:|
| I13864 | 6.62 centimorgans on chromosome 5 | 174 | 0 |
| I13865 | 8.35 centimorgans on chromosome 15 | 284 | 0 |
| I14737 | 10.39 centimorgans on chromosome 3 | 345 | 3 |

The [three-way comparison](02_medieval_networks/README.md) required both modern participants to match each other and the same medieval person at the same positions. Reassigning whole medieval matching profiles within the modern groups gave an average of 0.044 qualifying segments across 9,999 trials. The three observed matches exceeded every trial. This establishes an excess under that particular comparison. The site of burial anchors a connection to medieval Erfurt. It leaves open where the common ancestors lived.

The [exploratory checks](02_medieval_networks/outputs/partners.tsv) distinguish the candidates. The pairs on chromosomes 3 and 5 have an Ashkenazi participant in common. On chromosome 3 the modern partners carried opposite homozygous genotypes at three additional sites. The chromosome 5 and 15 comparisons involve six different people in total. Both partners in each comparison agreed with observed medieval alleles more often than their respective reference groups did, including on transversions.

The [reconstruction of chromosomes 5 and 15](06_shared_copies/README.md) found that both trios permit a shared allele at every high-confidence position examined. Under the assumption of sharing, the three genotypes determine that allele at 448 of 494 positions on chromosome 5 and 653 of 719 on chromosome 15. Substituting each of the other eleven Erfurt core individuals introduced conflicts in both comparisons. Chromosome 5 has more consistent copy assignments. Statistical phasing frequently lost track of the correct copy even in simulations with known sharing. The continuity of each stretch and any migration route remain open.

The [dating tests](07_dating_shared_copies/README.md) recovered the correct one of four historical dates from segment lengths in 36% of simulated examples. The chromosome 15 lengths resemble the older examples among segments long enough to qualify. Far fewer old segments meet that condition. On chromosome 5 a second Erfurt individual, I14738, appears to share the other copy carried by I13864. Neither match has a reliable historical date.

The [population dating study](08_italian_ashkenazi_dates/README.md) broadens the comparison to 780 pairs among ten Italian Jewish participants, eighteen Ashkenazi participants and twelve people buried at Erfurt. None of 1,200 simulations of separation in 200–500 CE followed by isolation reached the 56 observed Italian–Ashkenazi matches. Adding Erfurt improved recovery of four simulated histories from 51% to 58%. The models overpredicted sharing within the Ashkenazi sample, and a single long match on chromosome 4 changed the fit. The distinction between later separation and renewed contact remains open.

The [chromosome 4 comparison](09_chromosome4_network/README.md) found no additional participant compatible across the full 22.93-centimorgan match. Six additional Ashkenazi participants had overlapping shorter matches. Within a three-centimorgan stretch, their genotypes permit a shared allele at all 463 additional positions typed in the six. All eight people are compatible at 66 positions, of which 53 helped select the six. This exploratory observation leaves the continuity and date of the longer match open.

The [prediction study](10_background_prediction/README.md) fitted the demographic background using four comparisons on odd-numbered chromosomes. All six histories passed the joint check on those comparisons on the reserved even chromosomes. Even without chromosome 4, the two modern communities share 53 segments. None of 1,800 simulated panels with separation in 200–500 CE and subsequent isolation reached that count. Separation in 900–1200 CE reached it in 565 panels. The complete data fit none of the six histories. The numerous shorter matches and the exceptional modern chromosome 4 match remain difficult to explain together.

## Ten studies of shared ancestry

| Study | What the comparison adds |
|---|---|
| [Founder ancestry](01_founder_ancestry/README.md) | Shared stretches in 467 Ashkenazi participants show a small shift toward the Levantine reference. The array check fell short of its threshold. Scores across different chromosomes were weakly reproducible in two cohorts totaling 736 people. |
| [Medieval chromosome networks](02_medieval_networks/README.md) | Three modern cross-community matches also connect to Erfurt. At Tàrrega, even reassigned profiles supplied no comparable overlap. This limits comparisons between sites. |
| [Mediterranean formation](03_mediterranean_formation/README.md) | Changing the European reference moved earlier North African estimates by four to five percentage points. A new test on two withheld populations rarely detected a simulated 10% contribution. Its small estimates leave the size of a separate contribution unresolved. |
| [Diaspora exchange](04_diaspora_exchange/README.md) | Italian and Bulgarian Jews had similar sharing with the Erfurt core. Bulgarian participants shared more with the eastern Erfurt group. The difference in the balance of sharing fell short of the joint criterion for medieval and living samples. |
| [Eastern expansion](05_eastern_expansion/README.md) | Only two of 342 pairs with Lithuanian or Belarusian participants shared qualifying segments. Both involved western Ashkenazi participants. The comparison was sensitive mainly to large increases in detectable matches. |
| [Shared chromosome copies](06_shared_copies/README.md) | The two Erfurt trios differ in how consistently one can follow a single copy. Direct observations favored the shared-copy model on all check markers together. The smaller transversion comparisons favored alternatives. |
| [Dating the matches](07_dating_shared_copies/README.md) | Recombination simulations, local genealogies and variant ages leave the time of shared descent unresolved on both chromosomes. |
| [Italian–Ashkenazi population timing](08_italian_ashkenazi_dates/README.md) | Comparing all six types of pairs with simulated population histories identifies limits on early isolation and the dating value of the medieval samples. |
| [Chromosome 4 network](09_chromosome4_network/README.md) | A second Ashkenazi sample shows evidence of sharing a shorter stretch. The two original participants share seven neighbors on other chromosomes, a common result among matched pairs. |
| [Prediction from other comparisons](10_background_prediction/README.md) | A fixed background improves the comparison with the controls. In a six-way test, modern and medieval sharing together identify the simulated history in 50.3% of panels. |

The studies address different scales of ancestry. At a particular location a pair can share a long stretch with a medieval community even when genome-wide scores predict little about that connection. Several studies use the same public participants and earlier medieval measurements. Their agreement cannot serve as replication in independent samples.

## Evidence and reproduction

The [research plan](PLAN.md) relates the five original questions to the published literature and to earlier public comparisons. The [reconstruction design](06_shared_copies/DESIGN.md) and [dating design](07_dating_shared_copies/DESIGN.md) address the two trios identified in the second study. Each directory includes its design, input manifest, compact numerical tables, figures, report and verifier. The additional assay checks and exploratory analyses are identified in the respective designs. All ten studies concern autosomal DNA.

Run `python3 jewish_founder_populations/verify.py` from the repository root to replay the compact analyses and check the available inputs. Add `--all-inputs` on a workstation with every listed source staged. The [manifests](01_founder_ancestry/outputs/inputs.tsv) in the ten output directories give file identities and SHA-256 digests. The scripts use Python 3 with NumPy for the calculations and Matplotlib for figures. The searches use the existing C++17 segment model with OpenMP. The founder scan also uses PLINK 1.9. The [chromosome reconstruction](06_shared_copies/METHODS.md) uses pysam, Java and Beagle 5.5. The [dating analysis](07_dating_shared_copies/METHODS.md) uses Relate, CoalNN, GEVA and simulated controls. The [population simulations](08_italian_ashkenazi_dates/METHODS.md) also use SciPy and scikit-learn.

For a full reproduction, run each report's measurement or scan command in its study directory before running its analysis. Complete the medieval measurements before studies four through six and study eight. Complete the chromosome reconstruction before study seven and the population timing study before studies nine and ten. The verifiers recalculate statistics from saved interval and chromosome tables. Regenerating those inputs requires the large public arrays and the intermediate data described in their source studies.
