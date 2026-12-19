# How much of the long chromosome 4 match recurs?

**Six additional Ashkenazi participants carry genotypes compatible with the same short stretch inside the 22.93-centimorgan Italian Jewish–Ashkenazi match.** The evidence is strongest for sharing among the six. Connecting them to the original pair depends on a smaller set of markers that helped select them. No additional participant met the screen across the entire interval.

## The three-centimorgan intersection

The [population dating study](../08_italian_ashkenazi_dates/README.md) identified one exceptionally long match between an Italian Jewish participant and a western Ashkenazi participant. At positions where either person inherited the same allele from both parents, a shared chromosome would have to carry that allele. Their genotypes determine the required allele at [1,460 of 1,700 jointly typed positions](outputs/markers.tsv). Both participants carry two different alleles at the other 240. All 1,700 permit sharing, including 456 positions outside the earlier search and check grids.

We looked for the required alleles in 1,772 other people from the [Behar panel](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf) and 467 Ashkenazi participants in the [Bray study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636). One Romanian Jewish participant in Behar and eleven Ashkenazi participants in Bray each had at least one compatible [eight-centimorgan window](outputs/windows.tsv). One Bray participant also qualified across the right half. The [full-length screen](outputs/panels.tsv) recovered all 192 simulated carriers on each array, with no passing unrelated controls. An additional full-length carrier could still be absent from these samples or missed through errors in the original comparison.

![Twelve compatible windows within the chromosome 4 match and the distribution of shared neighbors outside it](figures/comparison.png)

Six Bray participants passed a further exploratory check for the same chromosome copy across a window. Their six windows overlap at **159.19–162.93 million base pairs on chromosome 4** in the GRCh37 reference, about three centimorgans. We examined that interval using two kinds of evidence.

* **Among the six**, [463 additional markers](outputs/unused.tsv) typed in everyone allowed a common allele at every position, including all 91 transversions. None of [5,000 random groups of six](outputs/random_groups.tsv) achieved this agreement. The median random group had incompatible genotypes at 32.3% of its markers. Nearby alleles tend to travel together, and these six people were selected for local agreement. The random comparison describes the extent of that agreement.
* **Across all eight people**, [66 positions](outputs/joint.tsv) had calls in everyone and allowed a common allele at each position. Eleven were transversions. The original pair had already constrained 53 of the 66 positions used to select candidates. The 463 additional positions above are specific to the comparison among the six.

The six show ordinary background similarity across [36,824 markers on the other chromosomes](outputs/relatedness.tsv). Of 5,000 random sets, 750 had at least as much mean similarity and 1,814 had at least as high a maximum. This makes the three-centimorgan overlap a useful lead for studying local sharing in Ashkenazim. Its frequency in other Jewish communities remains open.

## Can we follow the same copy throughout?

A genotype can permit sharing at every position even if the matching allele sometimes lies on one parental chromosome and sometimes on the other. We used statistical phasing to assign alleles to copies. For the original pair, the same two inferred copies agreed at 82.4–92.3% of [1,067 positions outside discovery](outputs/copies.tsv) across three reconstructions. The required 95% agreement proved difficult even with a true shared copy. **None of 64 positive controls passed.** Known continuous and deliberately alternating examples had very similar [agreement and switching rates](outputs/phase_summary.tsv).

The [shorter copy check](outputs/controls.tsv) also had poor sensitivity. It recovered seven of 192 carriers on the Behar grid and one of 192 on the Bray grid. The six selected participants therefore cannot provide a prevalence estimate. The earlier [array comparison](../01_founder_ancestry/README.md) also missed its frequency-correlation requirement. Both limitations keep the shorter signal exploratory. Compatibility across markers leaves the physical continuity of the original copy unresolved.

## Are the two original participants unusually connected?

Their only qualifying match to one another was on chromosome 4. A [Romanian Jewish participant](outputs/neighbors.tsv) matched the Italian Jewish partner and the Ashkenazi partner in separate parts of this interval. The two spans have no common position. Outside chromosome 4, seven people matched both original participants, including three Ashkenazi, two Italian Jewish and two French Jewish participants. For every one of the seven the partners matched at different positions.

Of the 44 other matched Italian Jewish–Ashkenazi pairs, [22 had at least seven shared neighbors](outputs/ranks.tsv). Excluding each pair's own matching chromosomes in addition to chromosome 4 reduced the count to 16 of 44. Neither comparison puts the original pair in the upper 5%. The available data support investigation of the shorter interval. They leave the age and origin of the full match unresolved.

See the [design](DESIGN.md), [methods and verification](METHODS.md) and the [separate population prediction test](../10_background_prediction/README.md).
