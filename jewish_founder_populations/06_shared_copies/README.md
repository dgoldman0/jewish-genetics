# Reconstructing the two Italian–Ashkenazi matches with Erfurt

The [earlier comparison](../02_medieval_networks/README.md) found two stretches of DNA where an Italian Jewish participant and an Ashkenazi participant matched each other and the same medieval person. **The genotypes of each trio permit a common allele at every position examined with high confidence. Whether these alleles traveled together on one chromosome remains unresolved.** Chromosome 5 has the more consistent statistical reconstruction.

| Chromosome | Italian Jewish sample | Ashkenazi sample | Erfurt sample | Common span |
|---|---|---|---|---:|
| 5 | ItalyJew3 | ashkenazy7e, eastern | I13864 | 6.62 centimorgans |
| 15 | ItalyJew10 | ashkenazy9w, western | I13865 | 8.35 centimorgans |

## What the genotypes tell us

If three people inherited the same copy, the common allele must be present in all three people at each marker. One person carrying two copies of the same allele fixes that choice. If everyone carries both alleles, either choice remains possible. Applying this reasoning to the [estimated medieval genotypes](METHODS.md) at a genotype probability of at least 0.90 gives the following conditional reconstruction.

| Chromosome | Markers compared | One possible shared allele | Two possible alleles | No possible allele |
|---|---:|---:|---:|---:|
| 5 | 494 | 448 | 46 | 0 |
| 15 | 719 | 653 | 66 | 0 |

The medieval genotypes [resolve 43 positions on chromosome 5 and 83 on chromosome 15](outputs/constraints.tsv) that the modern genotypes alone leave open. At the stricter 0.99 cutoff all 463 and 612 eligible markers remain compatible. The compatibility extends to 81 and 128 transversions at 0.90. These estimates use imputation, which reconstructs missing genotypes with a reference panel. The directly observed medieval evidence is much sparser.

![Additional marker conflicts and chromosome-label changes compared with controls](figures/compatibility.png)

**The match is specific within the Erfurt comparison.** We repeated the test with each of the other eleven Erfurt core individuals in the medieval position. At 156 and 225 high-confidence markers outside both earlier marker grids, the two selected trios had zero conflicts. All eleven [substitutions](outputs/substitutions.tsv) produced conflicts, ranging from 4 to 30 on chromosome 5 and 8 to 40 on chromosome 15. Each comparison used the sites where both medieval genotypes met the cutoff. At these additional sites the result persisted in the transversion comparison at 0.90. The samples were selected for overlapping matches, and nearby markers carry correlated information. This exploratory comparison measures specificity among these people.

The genotypes also distinguish a particular alternative. Imagine one copy shared by the two modern participants and a different copy for each modern participant's match with Erfurt. If these three pairwise matches were exact throughout, each allele copy would occur twice among the three people. That requires an even total count of the alternate allele at every position. We found odd totals at 190 positions on chromosome 5 and 277 on chromosome 15. Restricting to the new transversions at 0.99 left 14 and 15 such positions. The idealized three-copy arrangement is inconsistent with these genotype estimates. Shorter overlaps, errors and changes in which copies match remain possible.

## Can we follow the same copy from one end to the other?

The [registered test](DESIGN.md) phased each modern partner separately three times. At discovery markers we selected one copy from each person, then kept those choices fixed while testing other markers. All three chosen alleles agreed at **79.9–93.5%** of 323 check markers on chromosome 5 and **69.0–75.7%** of 490 on chromosome 15. Neither reached the required 95% in all three runs.

![Fixed-copy agreement and sensitivity with known shared chromosomes](figures/comparison.png)

The [calibration](outputs/recovery.tsv) explains why this shortfall cannot establish that the proposed stretch is absent. The full fixed-copy rule passed none of the 150 simulated trios with a known shared copy at either locus. Even with perfect medieval phase in the simulations, statistical phasing of the modern samples frequently changed the copy labels along the stretch.

The [exploratory analysis](FOLLOWUP.md) counted the minimum number of label changes needed to reconcile the estimates with a shared allele at every position. Chromosome 5 required 9–14 changes across all three people, comparable to a median of 14 in the simulated trios. Chromosome 15 required 34 changes in every run, compared with simulated medians of 16–17. The label assignments for I13865 alone require at least 18 changes, compared with two for I13864. These counts describe uncertainty in following the copies. They cannot be interpreted as recombination events. The simulations had a more favorable medieval reconstruction than the real data.

The [quarter comparisons](outputs/quarters.tsv) illustrate the difference. On chromosome 5 all three runs reproduced the same allele in all three participants at all 63 additional sites in the third quarter, and at 99–102 of 102 in the fourth. On chromosome 15 independently selecting labels in each quarter increased the three-way agreement to 462–463 of 490 positions. That improvement depends on allowing different copy assignments.

## What the directly observed medieval alleles add

A second test predicted the medieval allele using only positions where a modern homozygote determines the proposed common allele. On 87 check markers for I13864 and 109 for I13865, the shared-copy prediction scored above all four alternatives. Its lead persisted after dropping each quarter in turn. The [transversion checks](outputs/margins.tsv) on 15 and 20 positions favored alternatives. Only 38% and 40% of simulated positive examples passed the full direct test. These data offer a reason to pursue the matches and insufficient resolution to identify an uninterrupted chromosome.

## Reconstruction files and verification

The [methods and instructions](METHODS.md) describe the four marker tables in the untracked work directory. The [modern reconstruction files](outputs/files.tsv) retain alternative copies, uncertainty and observed alleles. The [conditional three-person files](outputs/conditional_files.tsv) give the possible common sequence and the remaining allele in each person where the genotypes determine them. The sequence covers measured markers only. Each inventory gives the file size in marker positions and a SHA-256 checksum. The compact records include all [eight assignments](outputs/copies.tsv), [simulation outcomes](outputs/controls.tsv), [label changes](outputs/switches.tsv) and [decisions](outputs/decisions.tsv).
