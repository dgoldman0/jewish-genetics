# Could a single chromosome copy explain each Erfurt trio?

The [three-way comparison](../02_medieval_networks/README.md) identified two intervals with distinct people and no opposite homozygotes on its additional markers. Both intervals were chosen after seeing those data. The new tests address which chromosome copies could account for those matches. The people and locations are fixed throughout.

| Chromosome | GRCh37 interval, inclusive | Italian Jewish participant | Ashkenazi participant | Erfurt core burial |
|---|---|---|---|---|
| 5 | 147188475–150955813 | ItalyJew3 | ashkenazy7e, eastern | I13864.AG |
| 15 | 79349337–87453736 | ItalyJew10 | ashkenazy9w, western | I13865.AG |

## Reconstructing the modern copies

Use the public Behar 2013 array, phased 1000 Genomes GRCh37 biallelic reference, archived GLIMPSE2 Erfurt calls, AADR v66.p1 observed alleles and the previous search and check grids. Confirm sample identities, genomic positions, allele orientation, imputed genotype probabilities, capture technology, reported dates, release assessments, contamination and damage. Exclude duplicate positions, ambiguous strand pairs, discordant alleles and missing modern calls. Record the intersections and separate discovery sites, earlier additional markers and markers outside both earlier grids. Positions outside the two grids may still share linkage and imputation information with the earlier tests.

For a common modern copy, a homozygote in either partner fixes its allele unless the other partner carries the opposite homozygote. Two heterozygotes leave two possibilities. Retain all conflicts and unresolved positions. Reconstruct both modern chromosome copies statistically using [Beagle 5.5](https://faculty.washington.edu/browning/beagle/beagle.html) ([Browning et al. 2021](https://doi.org/10.1016/j.ajhg.2021.08.005)), three runs per target, 1 megabase flanks, genetic map distances and no external reference panel. In each run exclude the other member of that pair. Use disjoint random seeds for the two partners. The other array participants form a shared background. Never supply the medieval estimates to the modern phasing runs.

## Three copies across the interval

For each reconstruction enumerate the eight ways to choose one statistical copy from each of the three individuals. Use only the earlier discovery markers to choose the triple minimizing the number of sites where any of the three alleles differ. Break ties by copy index. Carry those same labels through the whole interval. Evaluate the triple on the two other grids separately and combined. Restrict to phased medieval genotypes whose matching posterior is at least 0.90. Check the 0.99 threshold and transversions alone. Record the gain over choosing each person's other copy. Also divide each interval into four equal genetic spans and choose the copies again in each quarter using only its discovery sites. Local improvement can reflect errors in statistical phase or different inherited stretches. It cannot establish continuity.

Require at least 30 discovery and 30 additional high-confidence sites, including 15 outside both old grids, in the primary comparison. Require at least 95% three-way agreement on additional sites, at least 90% on the new subset and a positive advantage over all three single-copy substitutions. Require this result for all three runs. Check for positive advantage on transversions and at 0.99 in the first run. Persist a per-marker reconstruction with both modern estimates, the medieval pair and conditional common alleles in the untracked work directory. Record site counts, uncertainty and hashes in the study.

## The observed medieval alleles

Test the candidate without the medieval estimates or statistically phased modern copies. Use AADR single alleles at earlier check positions where a modern homozygote fixes the proposed shared allele S. Write the two other modern alleles as X and Y. A candidate shared copy predicts an ancient pair S and a background copy. Alternatives are X and a background copy, Y and a background copy, two background copies, or X and Y. The last possibility gives all three pairwise links through three different copies. Use the other individuals in the modern comparison panel for background allele frequencies. Predict an equal draw from either ancient copy, with 1% symmetric error for transversions and 3% for transitions. Rank models by summed log prediction scores. Linked positions prevent interpreting the sums as independent likelihood evidence.

Compare each alternative in turn. Require a positive margin over every alternative on the additional markers and their transversion subset, at least 50 and 10 observations respectively, and a positive margin after omitting each genetic quarter from the all-marker comparison. Repeat with all directly observed array sites as a sensitivity check. These observations share individuals, and potentially reads, with the discovery study.

## Recovery and limits

For each interval simulate 150 pairs using phased copies from the British, Iberian, Tuscan and Utah European ancestry panels of 1000 Genomes. Randomly assemble distinct donor copies S, X, Y, Z and W into S/X and S/Y, masking the same missing markers. Phase the two synthetic partners in the corresponding separate Beagle runs alongside the real samples. Evaluate known medieval pairs S/Z, X/Z, Y/Z, X/Y, Z/W and a half-interval sharing S with the remainder sharing X. Use the actual medieval probability mask and perfect simulated medieval phase as an optimistic benchmark for the fixed-copy comparison. For observed-marker calibration, draw one allele per covered position from each simulated pair with the listed error rates.

Evaluate each test against its own controls. Require at least 80% recovery of the shared configuration and at most 5% acceptance of each competing configuration before treating a test as discriminating. Report the recovery of forced and double-heterozygous alleles separately. Retain an unresolved outcome if either test lacks resolution. An inferred sequence can be a useful candidate even if full-length sharing is unresolved. The tests cannot establish identity by descent, a particular historical ancestor, or a migration route from matching genotypes alone.
