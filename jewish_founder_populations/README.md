# The formation and expansion of Jewish founder populations

When members of two Jewish communities share a long stretch of DNA, how often do both people also match a medieval person across that stretch? Among 77 modern matches between Ashkenazi participants and Italian, Turkish or Moroccan Jews, **three pairs met this criterion at Erfurt**. All three involved Italian Jewish participants. Each pair matched a different burial.

| Erfurt burial | Common span | Additional markers typed in both modern people | Incompatible genotypes |
|---|---|---:|---:|
| I13864 | 6.62 centimorgans on chromosome 5 | 174 | 0 |
| I13865 | 8.35 centimorgans on chromosome 15 | 284 | 0 |
| I14737 | 10.39 centimorgans on chromosome 3 | 345 | 3 |

The [three-way comparison](02_medieval_networks/README.md) required both modern participants to match each other and the same medieval person at the same positions. Reassigning whole medieval matching profiles within the modern groups gave an average of 0.044 qualifying segments across 9,999 trials. The three observed matches exceeded every trial. This establishes an excess under that particular comparison. The site of burial anchors a connection to medieval Erfurt. It leaves open where the common ancestors lived.

The [exploratory checks](02_medieval_networks/outputs/partners.tsv) distinguish the candidates. The pairs on chromosomes 3 and 5 have an Ashkenazi participant in common. On chromosome 3 the modern partners carried opposite homozygous genotypes at three additional sites. The chromosome 5 and 15 comparisons involve six different people in total. Both partners in each comparison agreed with observed medieval alleles more often than their respective reference groups did, including on transversions.

**The most useful next question is whether the same inherited chromosome copy connects all three people in each of those two intervals.** A future test could reconstruct the two chromosome copies in each person, compare the candidate copies against the alternate copies and require agreement across independently reconstructed stretches. An independent sample would show whether the pattern extends beyond these participants. The present overlaps alone cannot distinguish multiple lines of shared descent or establish a migration route.

## Five studies

| Study | What the comparison adds |
|---|---|
| [Founder ancestry](01_founder_ancestry/README.md) | Shared stretches in 467 Ashkenazi participants show a small shift toward the Levantine reference. The array check fell short of its threshold. Scores across different chromosomes were weakly reproducible in two cohorts totaling 736 people. |
| [Medieval chromosome networks](02_medieval_networks/README.md) | Three modern cross-community matches also connect to Erfurt. At Tàrrega, even reassigned profiles supplied no comparable overlap. This limits comparisons between sites. |
| [Mediterranean formation](03_mediterranean_formation/README.md) | Changing the European reference moved earlier North African estimates by four to five percentage points. A new test on two withheld populations rarely detected a simulated 10% contribution. Its small estimates leave the size of a separate contribution unresolved. |
| [Diaspora exchange](04_diaspora_exchange/README.md) | Italian and Bulgarian Jews had similar sharing with the Erfurt core. Bulgarian participants shared more with the eastern Erfurt group. The difference in the balance of sharing fell short of the joint criterion for medieval and living samples. |
| [Eastern expansion](05_eastern_expansion/README.md) | Only two of 342 pairs with Lithuanian or Belarusian participants shared qualifying segments. Both involved western Ashkenazi participants. The comparison was sensitive mainly to large increases in detectable matches. |

The studies address different scales of ancestry. At a particular location a pair can share a long stretch with a medieval community even when genome-wide scores predict little about that connection. Several studies use the same public participants and earlier medieval measurements. Their agreement cannot serve as replication in independent samples.

## Evidence and reproduction

The [research plan](PLAN.md) relates the five questions to the published literature and to earlier public comparisons. Each directory includes its design, input manifest, compact numerical tables, figure, report and verifier. The additional assay checks and exploratory analyses are identified in the respective designs. All five studies concern autosomal DNA.

Run `python3 jewish_founder_populations/verify.py` from the repository root to replay the compact analyses and check the available inputs. Add `--all-inputs` on a workstation with every listed source staged. The [manifests](01_founder_ancestry/outputs/inputs.tsv) in the five output directories give file identities and SHA-256 digests. The scripts use Python 3 with NumPy for the calculations and Matplotlib for figures. The searches use the existing C++17 segment model with OpenMP. The founder scan also uses PLINK 1.9.

For a full reproduction, run each report's measurement or scan command in its study directory before running its analysis. Complete the medieval measurements before the last two comparisons. The verifiers recalculate statistics from saved interval and chromosome tables. Regenerating those inputs requires the large public arrays and the intermediate data described in their source studies.
