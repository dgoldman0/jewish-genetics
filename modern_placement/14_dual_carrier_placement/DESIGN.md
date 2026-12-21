# Study 14. Single-hop placement versus dual-carrier concordance

## Question and scope

This retrospective diagnostic separates two ways a living participant's screened interval can connect to the medieval Erfurt and Tàrrega network:

1. **Single-hop placement** ([Study 11](../../historical_network/11_calibration/README.md)). A modern pair's 12-centimorgan (cM) window matches one medieval burial $A$ directly, and the search steps along a measured medieval segment $A \to B$ overlapping that window by at least 4 cM without requiring the modern seed to match $B$ independently.
2. **Dual-carrier same-locus concordance.** The same frozen modern seed matches both medieval burials $A$ and $B$ independently, and $A$ and $B$ also share a measured medieval segment overlapping that same window by at least 4 cM.

Single-hop placement under monotone burial-mean ordering (`mean_ce(B) <= mean_ce(A)`) previously yielded 122 extended participants against a matched-reassignment mean of 110.3 (`p = 0.2254`). Study 10 in the sibling toolkit showed that monotone burial-mean ordering drops contemporaneous medieval links whenever radiocarbon midpoints differ slightly. Here we test whether (a) undirected calendar-compatible traversal rescues single-hop placement, (b) dual-carrier same-locus concordance separates real shared haplotypes from matched reassignments, (c) both survive holding out each individual medieval burial in turn (especially `I14903.AG`), and (d) diploid imputed genotypes on the concordant loci favor one transmitted chromosome copy over opposite copies in the middle person.

## Reassignment tests and controls

Use the canonical primary panel `panel.jsonl` (`sha256: 1d1d1467c24e5b0c23fbb3c11ea58d5002daaccfb5bf2b55ecd263216daf9c5a`) and the 10 site/stratum/assay reassignment blocks from [Study 11](../../historical_network/11_calibration/outputs/blocks.tsv) with seed `1348` and `9,999` draws.

- **Undirected single-hop placement:** Traverse all measured non-reserved historical segments in both directions carrying physical and genetic intersection of at least `4, 6, 7, 8, 10, 12 cM`. Repeat after holding out `I14903.AG` symmetrically from entries, links, and its reassignment block.
- **Dual-carrier same-locus concordance:** For every modern seed directly matching at least two distinct non-reserved medieval origins, count pairs $(A, B)$ with a measured link overlapping the common modern span by at least `4 cM` (and separately `8 cM`). Collapse overlapping seeds to distinct 10 cM chromosome bins (`(chrom, floor(start_cm / 10))`) and count distinct modern participants.
- **Specificity control:** Count dual-carrier pairs $(A, B)$ sharing a measured link on *any* chromosome regardless of interval overlap.
- **Movable-only and leave-one-out holdouts:** Restrict to origins in blocks of size at least 2 (excluding singleton blocks `I14852.AG.TW` and `I14897.AG.TW`), and hold out `I14903.AG`, `I14741.AG.TW`, `I13863.AG.TW`, `I14850.AG`, and `I14903.AG + I14741.AG.TW` in turn.

## Diploid single-copy checks

Test every concordant four-person quartet (`M1, M2` from the public Bray Ashkenazi array `BB.npz` and `A, B` from archived GLIMPSE2 diploid calls `ch*.h5` in `tarrega_erfurt_kinship/03_diploid_imputation_ancibd`) inside the overlapping interval:

- **Per-site allele alignment:** Match exact GRCh37 physical coordinates against `v66.p1_2M_compatibility.aadr.patch.PUB.snp` and check allele polarity directly against `I14903.AG` raw pseudo-haploid calls (`>= 0.99` agreement at high-confidence homozygous sites).
- **High-confidence 4-way compatibility:** Require both modern calls present and both medieval GLIMPSE2 posteriors `GP_max >= 0.99`. Count 4-way opposite homozygotes (`min(g) == 0` and `max(g) == 2`) across all sites and transversions alone, locate any conflict positions to distinguish internal discordance from edge recombination breakpoints, and count zero-conflict carriers across all 467 Bray individuals.
- **Four-person diploid genotype likelihoods:** Under Bray allele frequencies and genotyping/imputation error $\epsilon = 0.005$, compare one shared allele copy across all four individuals ($H_{\text{1copy}}$) against two opposite copies carried through $A$ ($H_{\text{2copy-A}}$), two opposite copies carried through $B$ ($H_{\text{2copy-B}}$), and independent modern and medieval shared copies ($H_{\text{sep}}$), separately on all sites and transversions.

## Identifiability limits

This analysis is retrospective and reuses the frozen modern entries, medieval segment table, and GLIMPSE2 imputations. Summed log-likelihood ratios across linked markers measure relative model fit, leaving calibrated posterior odds unestimated. A single shared chromosome copy supported across ~20–24 generations in a bottlenecked founder community indicates survival of a medieval family haplotype, leaving direct lineal descent from a specific buried skeleton unresolved.
