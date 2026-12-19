# Measuring the resolution of local genealogies

## Samples and measurements

The [design](DESIGN.md) fixes the trios and dates. The [assay records](outputs/assays.tsv) reproduce the dates, contamination fields, damage flags, coverage and release assessments in [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). The coordinates are GRCh37. All four records pass the release assessment. The 1240k capture records have mitochondrial match intervals with lower limits of at least 0.986. I13865 and I14738 have damage warnings. The separate shotgun record for I14738 lacks those quality estimates in this table. We retain both observations separately, with transversions checked for sensitivity to damage.

[Waldman and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC9793425/) report radiocarbon results for ten people from this cemetery. We use the released 1250–1400 CE intervals as a range of possible sampling times. Neither the midpoint nor the endpoints constitute individual dates. The fixed midpoint of 1325 CE lies 24.11 generations before the reference year 2000 at 28 years per generation.

We retain the [aligned array positions](../06_shared_copies/METHODS.md), independently phased modern participants and imputed medieval genotypes from the previous study. At a heterozygous position in I13864, a modern homozygote can specify the allele that would have to be shared. Only sites with such a specified allele distinguish the proposed copy from its counterpart. We compare them with I14738 at imputed homozygotes passing the same probability threshold and at observed single alleles from each assay. A directly sampled allele can come from either chromosome. Linked sites, shared imputation references and the two assays of one individual preclude treating each comparison as an independent trial.

The [flank check](outputs/flanks.tsv) uses I for the Italian Jewish participant, A for the Ashkenazi participant and E for the Erfurt sample. A pair label denotes opposite homozygotes. A censored end denotes the edge of the tested marker range. Under exact calls, the distance between two incompatible sites is an upper bound on a continuous extension across the proposed interval.

## Three paths through a local tree

Each simulated tree chooses its first merging pair uniformly. Times increase into the past. Let the root time be t, the first merger s and each tip time aᵢ in generations. The first merger is uniform between the older of its two tips and t. For the first pair the branches that separate each tip from the other two have lengths s − aᵢ. For the remaining tip the combined length is 2t − s − aᵢ. Denote the three lengths by wᵢ and their sum by W.

Independent Poisson crossovers give a tract length L in centimorgans with exponential rate W/100. At each end, choose the separated tip with probability wᵢ/W. The pair excluding that tip extends beyond the boundary by an exponential distance with rate (W − wᵢ)/100. Every other path ends there. At most two distinct pairs can extend beyond the two boundaries. The shortest pair and the common interval therefore have equal length under exact endpoints. Before applying the original thresholds we perturb the six measured endpoints independently. The default standard deviation of 0.25 centimorgans and alternatives are assumptions.

For each date and setting we draw 160,000 training and 160,000 test tracts. We draw L from an exponential distribution with mean 5 centimorgans to increase coverage of long segments, then weight observations by the ratio of the desired density to the sampling density. For a random locus an additional factor LW/100 accounts for length bias. The [selection estimates](outputs/selection.tsv) give the weighted rate of passing all three 8-centimorgan thresholds and the 4-centimorgan overlap threshold. These are probabilities in a model of ancestral tracts. The original detection procedure also depends on marker density, genotype patterns and local background sharing.

Within each date we normalize the surviving weights. For each pair we bin the excess over 8 centimorgans at 0.4, 0.9, 1.8, 3.5 and 7 centimorgans. We bin the gap between the shortest pair and the common interval at 0.15, 0.5 and 1 centimorgans. We classify test tracts by the highest training frequency in their joint bin, dividing ties equally. The [confusion tables](outputs/length_recovery.tsv) report probabilities, with equal weight per date. The separate [local score](outputs/fit.tsv) measures resemblance to the three pair lengths and overlap as described in the [resolution checks](RESOLUTION.md). Its scale depends on the chosen kernel. The primary chromosome 5 gap tails have only about one effectively contributing observation each. The larger endpoint errors support more stable comparisons.

## Two estimates of common ancestry

The marker grid extends one million bases beyond each common interval on each side. We retain markers with complete modern genotypes, a medieval genotype probability of at least 0.90, an ancestral allele matching one of the two alleles in the 1000 Genomes annotation and variation in the 750 public donor copies. We use the reported ancestral base regardless of capitalization for the genealogy programs. In the six observed runs each participant contributes both copies. The earlier fixed assignments select the three tips to follow throughout. The conditional consensus sequence never enters these programs.

For 16 donor sets per date and chromosome we copy the same donor haplotype into one chromosome of each person across the observed common interval. The three other copies come from different donors. The simulated age determines which tip separates at each edge and how much farther the surviving pair extends, subject to the available flanks. Modern label errors in a second run follow the earlier Beagle reconstructions of the same donor pairs, using the nearest informative marker and choosing the overall label at discovery markers. Medieval phase stays correct. Each test conditions on the observed span. It measures the extra time information in the retained alleles and flanks. The simulation omits new mutations on the copied sequence and leaves the observed genotyping grid fixed. It supplies a limited test of these inputs, with age variation concentrated in the flanks.

* [Relate 1.2.4](https://myersgroup.github.io/relate/getting_started.html) uses 26 haplotypes, including 20 background copies, 20,000 effective haploid genomes, a mutation rate of 1.25 × 10⁻⁸ per base per generation and the local genetic map. The two medieval tips carry the sampling offset. We encode ancestral and derived states as 0 and 1 with symbolic allele labels, keep polymorphic markers and check that the three paths reach their first common node at the same time. We report the median node age over markers inside the interval. The genotyping array misses most sequence mutations.
* [CoalNN](https://pmc.ncbi.nlm.nih.gov/articles/PMC10581698/) uses the published CEU array weights, trained for contemporary chromosomes with a mutation rate of 1.65 × 10⁻⁸. The six channels describe allele disagreement, joint derived status, genetic distance, physical distance, minor allele frequency and agreement run length. We supply zero padding for missing context and zero initial distance. The model uses 829 flanking markers on each side, more than these windows provide. For each mixed pair we add half the medieval offset to the predicted time, approximating the time implied by the same total path length. We take the largest pair time at each marker and then the median across the interval. This adjustment cannot reproduce training with dated tips.

The [diagnostic table](outputs/diagnostics.tsv) gives the observed range across reconstructions and the range among control replicates, in generations. The [recovery table](outputs/recovery.tsv) distinguishes direct readings from leave-one-replicate-out predictions. The [broader comparison](outputs/binary.tsv) uses the same exclusions.

## Variant ages

[GEVA](https://doi.org/10.1371/journal.pbio.3000586) uses a separate set of 120 modern sequence samples, the first 30 identifiers in sorted order within each of CEU, GBR, IBS and TSI. At each locus we require an uppercase ancestral annotation matching the reference base, a forced alternate allele on the conditional sequence, a medieval genotype probability of at least 0.90 and 4–23 copies among 240 chromosomes. Among the four eligible variants per interval we select the least frequent, breaking ties by position. The original trios supply no chromosomes to the age fit.

The known-age control uses msprime to simulate four million bases in 120 diploid individuals with an effective population size of 10,000, recombination rate 10⁻⁸ and mutation rate 1.25 × 10⁻⁸ per base per generation. We select the single-mutation site nearest the center in the same frequency range. GEVA uses 10,000 effective individuals, the same mutation rate and the public genetic maps for the empirical regions. Each converted marker's genetic position must agree with the source within 0.0001 centimorgans. The [age table](outputs/ages.tsv) reports mutation (M), recombination (R) and joint (J) estimates, before and after GEVA's pair filtering.

The [build script](build_geva.py) gives the random seed and generator shared C++17 storage across translation units. They otherwise have separate file-level instances initialized from the clock. GEVA's nearest-neighbor queue uses the caller plus the requested number of background workers. We set that number to zero so one thread processes samples in input order, using seed 1907. We checked [identical pair and site files](outputs/replication.tsv) in two runs for each variant. The original distance code in this version counts a disagreement in only one orientation when ranking neighbors. We retain the published implementation and request up to 10,000 pairs of each type, above the available numbers. The allele estimates remain diagnostic.

## Reproduction

The [input manifest](outputs/inputs.tsv) records public inputs and SHA-256 checksums. Start from the completed [chromosome reconstruction](../06_shared_copies/METHODS.md) with its work files and the earlier imputation and reference files available. Use Python 3.11 with NumPy, Matplotlib, pysam, PyYAML, PyTorch 2.8.0 CPU, msprime 1.3.4 and tskit 0.6.4. The numerical workstation used NumPy 2.4.6 and pysam 0.24.1. Use one thread for each numerical library.

Place these archives under the untracked work directory. Extract the first two with the leading directory stripped, into `relate` and `coalnn` respectively. Extract the weights into `weights` preserving the internal directory structure. The build script extracts the last archive itself.

* [Relate static archive](https://myersgroup.github.io/relate/download/relate_v1.2.4_x86_64_static.tgz) as `relate.tgz`
* [CoalNN sources](https://codeload.github.com/PalamaraLab/coalNN/tar.gz/9260493e38018db142a09ff6801192ba54d7ba6d) as `coalnn.tgz`
* [CEU GRCh37 weights](https://raw.githubusercontent.com/PalamaraLab/coalNN_data/main/CEU_hg19.zip) as `ceu.zip`
* [GEVA sources](https://codeload.github.com/pkalbers/geva/tar.gz/edeafb75c1aeccba784a4ba678607fa2ab62a5da) as `geva.tgz`

From this directory run the following commands. The annotation script fetches two indexed ranges of the 1000 Genomes release and their indexes. The comparison, genealogy, allele and flank programs need the staged public files. The figure and compact verification can run on a separate machine with NumPy and Matplotlib.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B build_geva.py
python3 -B annotations.py
python3 -B compare.py
python3 -B trees.py
python3 -B alleles.py
python3 -B flanks.py
python3 -B lengths.py
python3 -B analyze.py
python3 -B verify.py
```

The verifier replays the primary length simulation and the recovery statistics from the compact tables. With staged inputs it also replays the other eight length settings, recomputes the genotype bounds, checks the selected variants and compares the GEVA outputs. A complete rerun of the genealogy programs requires the earlier measurement commands.
