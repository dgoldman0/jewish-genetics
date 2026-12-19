# Methods and reproduction

## What can be counted

A match is a reported stretch of DNA between two people. A region joins matches on the same chromosome when they overlap by at least one base pair, including chains. A local copy group assigns one transmitted chromosome copy to one or more overlapping matches. The assignment describes how people could share DNA at these positions if each match represents continuous inheritance. It gives no count of ancestors across different positions. A recombination within a reported match, a missed match or a false positive can change the assignment.

The [design](DESIGN.md) fixes the primary comparisons. [Additional genotype checks](CHECKS.md) and [coverage and relatedness comparisons](EXTENSIONS.md) followed inspection of the data. The simulation diagnostics address [how ancestral paths are stored](TREE_RECORDING.md), [comparison at similar counts](COUNTS.md) and [random draws for detection](DETECTION.md).

### Public samples and markers

We used the [pooled segment calls](../08_italian_ashkenazi_dates/outputs/segments.tsv) from ten Italian Jewish and eighteen Ashkenazi Jewish participants, keeping matches at least eight centimorgans long that passed the original marker check. We excluded chromosome 4 as in the [prediction study](../10_background_prediction/README.md). Eight Italian Jewish and seventeen Ashkenazi participants contributed to the resulting [53 matches](outputs/calls.tsv). The alternative frequency model's longest physical overlap with the same pair is recorded as a fraction of the pooled call. All locations use GRCh37.

The [alignment](outputs/alignment.tsv) uses the Behar et al. 2013 public panel, genetic maps and phased genotypes for 404 European participants in the 1000 Genomes Project, and [Bray et al. 2010](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636). We matched unambiguous alleles by position and variant identifier to the phased donors. For Bray we checked variant identifiers, chromosomes, allele orientations and available reference coordinates. Additional Bray sites require a unique reference position outside the Behar array, a call rate of at least 98% and minor allele frequency of at least 5%. The [manifest](outputs/inputs.tsv) lists the public accessions, input sizes, tools and SHA-256 digests.

### Assigning overlapping calls to copies

[Each test](outputs/tests.tsv) concerns one pair or a set of pairs with a common intersection. Within each region, we enumerated partitions of the matches. Each label in a partition represents one chromosome copy, shared by all people participating in the matches with that label. Each person can have at most two labels at a position. A person with just one label also has an unconstrained second copy. For example, 00 assigns two matches to one copy and 01 assigns them to different copies. For three people we also tested three pair-specific copies, with individual genotypes formed from X and Y, X and Z, and Y and Z.

At each fully typed marker we enumerated the two possible allele states per label and asked whether their diploid sums could give all the observed genotypes. The shared allele can vary freely across sites. This test never observes which physical chromosome carries an allele at successive sites. For instance, a perfect triangle of three distinct copies always permits a common allele at a biallelic marker, since at least two of X, Y and Z have the same state. Each person then carries that state. This explains why simple compatibility accepts all the clean triangle controls.

We required an intersection of at least two centimorgans, 50 complete markers outside discovery including eight transversions and 15 markers outside both earlier grids. We allowed at most 1% conflicts outside discovery, 2% on the new markers and one conflict among transversions outside discovery. The [assignment table](outputs/assignments.tsv) also counts discovery conflicts for exact consistency. The [endpoint check](outputs/trimmed.tsv) moves each end inward by 0.25 centimorgans where possible. A short remnant can fall below the marker or length requirements.

We retained a partition of a region when every label connected through overlap and its restriction to each informative intersection passed. Thin intersections leave both possibilities open when the graph allows them. The [main calculation](outputs/region_bounds.tsv) checks each match on its own full span as well. The [overlap-only calculation](outputs/overlap_bounds.tsv) takes each input match as given. The range sums local minima and maxima across regions with feasible assignments. The counts are conditional on the model and the empirical error thresholds.

Each [control](outputs/assignment_controls.tsv) used distinct donor people within the trial and the actual missing calls. We tested 128 trials per assignment type per intersection, then changed each typed genotype to another state with probability 0.001. In the three-match comparison with one common participant we alternated between that person's two copies for the separate assignment. The [exploratory comparison](outputs/exclusive_controls.tsv) requires all alternative assignments to fail. The [four-person calculation](outputs/quartet.tsv) partitions all six edges subject to the same diploid limit. The [genome-wide comparison](outputs/background.tsv) centers and scales called dosages across the three participating communities and sets missing standardized values to zero. For each quartet we measured mean and maximum pair similarity outside chromosome 7 over 77,142 markers, requiring 98% call rate and 5% minor allele frequency. Each of 5,000 draws kept the community counts fixed.

### Following the same copy along an interval

Beagle 5.5 estimated the two haplotypes for each role separately, with up to one centimorgan of flanking sequence, 297 background participants outside both focal communities and the simulated examples for that role. The other focal participants were excluded. Each test had 32 implanted common copies and either 32 unrelated controls for an individual pair or 32 separate-copy controls for an intersection. Trios had 32 further triangle controls. We gave the controls unrelated flanks. Each of the 155 roles used three seeds. The [job table](outputs/phasing.tsv) records input and output digests.

We selected the combination of chromosomes maximizing complete agreement on the discovery sites. Each run needed at least 95% agreement elsewhere, at least 90% in each half and a positive advantage over replacing any one chosen copy. The [scores](outputs/phase_scores.tsv) include all runs. Beagle used both marker sets for estimation, so withholding sites from selection provides only a partial check.

[Relate 1.2.4](https://myersgroup.github.io/relate/getting_started.html) reconstructed local trees from the phased test participants and ten fixed background participants. We used the genetic map, 20,000 effective haploid genomes, mutation rate 1.25 × 10⁻⁸ per base per generation and polymorphic markers called in every focal person. For each local tree we checked whether a single edge separated the chosen chromosomes from all others, accepting either side of the split. We required that split at 80% of markers across all three seeds and both allele polarizations in observed groups. The first orientation uses the more frequent donor allele as the reference. Each control used one seed and one orientation, an easier condition. We tested 32 controls per type for [overlaps](outputs/trees_overlap.tsv) and eight per type for [individual pairs](outputs/trees_pair.tsv). The [per-test results](outputs/control_recovery.tsv) report recovery separately. These trees supply a topology check only.

### Additional modern and medieval participants

Where a compatible modern pair has at least one homozygote, the shared copy must carry that allele. We tested each of 1,772 remaining Behar participants and 467 Bray participants on all available required alleles for each full match. A separate scan used four-centimorgan windows at one-centimorgan steps plus the final window. We required 95% coverage, 35 called required alleles, five transversions and 15 markers outside discovery. Conflicts could reach 1% overall, one on transversions and 2% outside discovery. Each [search](outputs/carrier_search.tsv) needed at least 103 recoveries and at most one passing unrelated person in 128 trials per type. We counted a person once per match and search type. Multiple [Bray candidates](outputs/candidates.tsv) from one interval had to agree on at least 50 fully typed additional sites including ten transversions, with at most 1% conflicts and one transversion conflict. We compared their conflict fractions with [1,000 equally sized sets](outputs/random_groups.tsv) from the same array. Linkage between neighboring markers and selection of these groups prevent treating these ranks as independent significance tests.

We checked the dates, assay, reported damage, contamination assessments, relatedness flags and marker counts of the [30 medieval people](outputs/roster.tsv) against the public records used in the [medieval network study](../02_medieval_networks/README.md). The Erfurt rows passed the source assessment. We retained the damage warnings. The 23 Erfurt samples include three combined 1240k and Twist assays. We compared merged and capture-only observations for the seven Tàrrega participants. We verified the GRCh37 grid and transversions and reproduced all 802 archived modern–medieval matches from the source tables. For each modern pair and burial we took the longest common overlap across both archived matches and the modern segment. We required four centimorgans and at least 20 directly observed informative markers including five transversions. At each position the score is agreement with the required allele minus the fraction agreeing among other typed people at that cemetery. We averaged across positions and required a positive difference for both marker sets. The [assay comparison](outputs/assay_checks.tsv) restricts the peers to the same assay, then also excludes flagged relatives from the peers. A flagged focal individual retains that designation.

For 12 unrelated Erfurt core samples we verified the original orientation and observation records and screened imputed diploid genotypes with posterior probability of at least 0.90. Controls copied the observed missingness. The [secondary test](outputs/conditioned.tsv) uses each individual's own mask across the intersection of a modern trio. It requires 70% coverage, 75 required calls, ten transversions and 25 markers outside discovery. Each mask has 128 implanted carriers and 128 unrelated controls, tested again after a random 1% genotype perturbation. Direct observations are compared with the other core individuals. Imputation errors correlated across sites or people may differ from these controls.

### Simulated inheritance

We used the [six historical models](../10_background_prediction/DESIGN.md) and every third member of their 300 test backgrounds. For each history and background we drew the split and any transfers once and generated the 21 autosomes separately with recombination in msprime 1.3.4. Each simulated panel had 10 and 18 diploid participants. The continuous coalescent used genetic lengths in centimorgans, recombination rate 0.01 per unit and a 120-generation horizon. We traced between-group pairs of haploid samples, applying the earlier modern detection rates by linear interpolation on true segment length. We counted segments of at least eight centimorgans and recorded detected segments of six to eight centimorgans separately. This approximates ascertainment. It omits endpoint error, merging of adjacent matches, array false positives and the pair and individual multipliers in the earlier count model.

The [tskit 0.6.4 segment definition](https://tskit.dev/tskit/docs/stable/ibd.html) depends on the recorded path to the common ancestor. We kept [default output](outputs/simulations.tsv) for comparison. We then retained intermediate nodes with `coalescing_segments_only=False` and measured each tree sequence again after simplifying it. We checked the common-ancestor times of four cross-population haplotype pairs at three positions per chromosome. The analytic check integrates the earlier pair model from eight centimorgans with 0.125-centimorgan steps through 40 centimorgans, assigning the remaining tail to the final bin. The [paired detection check](outputs/detection_checks.tsv) preserves population draws, chromosome seeds and unthinned counts. The [main results](outputs/independent.tsv) use a separate detection stream per chromosome.

For a maximal simultaneous overlap at least two centimorgans long, we traced all the participating haplotypes back at the midpoint and counted whether they had reached the same ancestral lineage by 40, 60 and 80 generations. Comparisons of overlap patterns require 30 panels with 40–66 detected segments. The [additional runs](outputs/independent_extra.tsv) use two fresh draws for each of 300 backgrounds under one selected history. The [benchmark](outputs/benchmark.tsv) reports empirical 2.5th, 50th and 97.5th percentiles and repeats the calculation using only the first qualifying draw per background. A second sensitivity excludes overlaps where a person contributed both chromosome copies.

## Reproduction

Start from the study directories and staged public resources used for [reconstruction](../06_shared_copies/METHODS.md), [dating](../07_dating_shared_copies/METHODS.md), [population models](../08_italian_ashkenazi_dates/METHODS.md), the [chromosome 4 network](../09_chromosome4_network/METHODS.md) and the [frozen demographic backgrounds](../10_background_prediction/METHODS.md). The software includes Python 3.11, NumPy, Matplotlib, bcftools 1.25, Java, Beagle, Relate, msprime and tskit. Run the following in this directory. Workstation intermediates stay under `work/`.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B align.py
python3 -B constraints.py
python3 -B expand.py
python3 -B history.py
python3 -B context.py
python3 -B conditional.py
python3 -B phase.py
python3 -B trees.py overlap 1
python3 -B trees.py pair 8
python3 -B ancestry.py --workers 12
python3 -B ancestry.py --full --legacy --workers 12
python3 -B ancestry.py --extra --legacy --workers 12
python3 -B ancestry.py --full --workers 12
python3 -B ancestry.py --extra --workers 12
python3 -B record.py
python3 -B analyze.py
python3 -B verify.py
~~~

The two legacy commands reproduce the earlier detection streams for comparison. The compact verification needs Python and NumPy. It rebuilds the regions, checks genotype logic against every complete three-person genotype pattern, checks the empirical thresholds, pairs the simulation series and recalculates the summary tables. With workstation inputs it also rehashes genotype, map and phasing files, repeats the observed genotype assignments and phased scoring, and checks the local tree summaries. Regenerating the trees and genealogies requires the corresponding commands above.
