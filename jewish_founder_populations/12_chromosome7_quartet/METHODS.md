# Methods and reproduction

The [study design](DESIGN.md) fixes the participants, thresholds, controls and comparison outside chromosome 7. Additional records specify the [phasing window](WINDOW.md), [length sensitivity](ENDPOINTS.md), [test on unused markers](BRAY.md), [comparison of the two halves](HALVES.md) and [checks for repeated samples](SAMPLES.md). Each record states which observations led to the next test. The [input manifest](outputs/inputs.tsv) gives the sources, sizes and SHA-256 digests.

## Participants and groups

The public Behar et al. 2013 panel contains 1,774 people. We used the [325-person roster](../../medieval_jewish_diaspora/04_sepharad_segments/outputs/people.tsv) and verified its row indices against the source sample map. The [34-person subset](outputs/participants.tsv) comprises ten Italian Jewish participants (I), nine eastern Ashkenazi participants (E), nine western Ashkenazi participants (W) and six from the French Jewish sample (F). The latter has the source category Ashkenazi_French_Jewish. The [original paper](https://doi.org/10.3378/027.085.0604) groups France, Germany and the Netherlands together in its western Ashkenazi comparison. Our primary contrast is between F and W within this broader group. Distinguishing the sample labels allows a direct comparison. Neither label identifies where an inherited chromosome entered a population.

### Pairwise matches and allocation of labels

We regenerated all 561 pair comparisons on the GRCh37 discovery grid of 94,891 sites using the [original diploid detector](../../medieval_jewish_diaspora/04_sepharad_segments/scan.cpp). The detector identifies runs of markers with estimated sharing probability at least 0.8. We retained runs at least eight centimorgans long after rounding to 0.001 centimorgans, with at least 75 additional jointly called markers and at most 1% opposite homozygotes. The [new calls](outputs/segments.tsv) reproduce the 323 qualifying matches previously available for these samples and include the 15 previously unsearched French–French pairs.

Pooled frequencies use all 325 people, bounded between 0.01 and 0.99. For the regularized search we add the expected allele count from 20 pooled chromosome copies to the observed count in each group, add 20 to the number of observed copies, then apply the same frequency bounds. We average the two participants' group estimates. For the genome-wide sensitivity F and W share one estimate throughout, independent of which six people receive the French label. The separate endpoint checks use W and F separately or combine W with E as in the earlier population comparison. We reconstructed the full chromosome 7 probability runs before the length filter and checked every eligible target call against the compiled detector.

We enumerated one Italian Jewish participant and every set of three among the remaining 24 people. We required all six pairs to have qualifying matches on the same chromosome, taking the maximum start and minimum end of each six-match combination. We counted [common spans](outputs/quartets.tsv) at four and eight centimorgans and merged regions sharing at least one base pair. The original map interpolated to the array gives 8.900845 centimorgans for the selected span. The detector grid uses rounded map values and gives 8.900800.

For the primary test we excluded chromosome 7. For each western participant we counted matches with all ten Italian Jewish participants. The difference is the total in F divided by 60 possible pairs minus the total in W divided by 90. We assigned six labels to the 15 western participants in every possible way, moving each person's entire profile together. The two-sided tail is the fraction of absolute differences at least as large as observed, including ties. We used integer units for counts and thousandths of a centimorgan for length. Sensitivities use total length and the number of occupied pairs, divided by opportunities. The [omission tests](outputs/comparisons.tsv) keep the segment calls fixed and recompute denominators and allocations after each omission. Eastern participants are a descriptive comparison. Under the design, a positive result requires a tail of at most 5% for the primary test and consistent direction under every omission and the alternative frequency estimate. Exchangeability of the 15 western participants is a test assumption.

## Predicting chromosome copies

All 429 original positions are usable for comparisons within the same array. For comparisons to the phased reference we matched unique positions, variant identifiers and nonambiguous alleles, allowing strand complement and reversal. We checked the earlier alignment against all genotypes in the target interval. Of 428 aligned positions, 185 belong to the original search grid, 149 to the earlier check grid and 94 to neither. Predicting one person from the other three uses sites where all three have measurements and at least one is homozygous, with no opposing homozygote. The predicted allele is the one carried by the homozygote.

Each of the four phasing panels contains the target participant, all 1,770 people outside the quartet in the source array and 404 unphased diploid controls from the CEU, GBR, IBS and TSI panels of the [1000 Genomes Project](https://doi.org/10.1038/nature15393). We retained the published phased copies as reference answers. The 404 controls recur in all four roles. Their haplotypes, ancestries and possible reference phase errors limit transfer of performance to the quartet.

The chromosome-wide pilot used 14,608 aligned markers. [Beagle 5.5](https://doi.org/10.1016/j.ajhg.2021.08.005) completed the window containing the target, then reached the 300-second pilot limit during the second window. The 12 main jobs used the first 2,837 markers through position 22,482,415, a single thread per job, three seeds per participant, default phasing iterations and no imputation of additional sites. We checked the genotype sums and the output marker order. The [pilot comparison](outputs/pilot.tsv) matched all 405 target and control participants at all 428 sites in the first run. The table of [phasing jobs](outputs/phasing.tsv) records seeds and digests.

For each control we selected one of its phased copies at random. We simulated three companions by pairing the common copy with haplotypes from three different other donors. In three alternatives the common copy changes to the control's other copy at one third, one half or two thirds of the genetic length. A final alternative takes the common copy from another donor. These simulated companions supply the predicted alleles only. The target genotype and phase estimate stay fixed across alternatives. The control panel is identical across roles except for the observed target participant.

At heterozygous sites with predictions, we chose the copy agreeing most often on discovery markers, choosing the first copy on ties. For [each trial](outputs/scores.tsv) we required at least ten informative discovery positions, 20 off discovery and five off discovery in each genetic half. We required at most 1% incompatible typed predictions overall and one incompatible transversion. In every seed the selected copy had to agree at 95% or more of informative positions outside discovery and 90% in each half. Beagle saw the genotypes at all markers, so the test withholds marker predictions from copy selection only. Positive interpretation requires at least 80% recovery and at most 5% acceptance for each alternative in every role. The same threshold applies to missing or inadequate trials, which count as failures. This test concerns statistical phase. A reciprocal exchange of physical copy labels after a breakpoint can leave all diploid genotypes unchanged.

## The second array

The earlier [five candidates](../11_repeated_haplotypes/outputs/extensions.tsv) came from 467 retained participants in [Bray et al., GSE23636](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636). We checked all 26 subsets of size two through five on the previous additional sites. Only the trio with indices 304, 356 and 384 met the criterion among groups of at least three. We froze these three for a test on further markers. The 1000 Genomes GRCh37 reference reproduced all 117 previous additional positions by identifier. We excluded those markers and every Behar position. Of 576 additional uniquely mapped sites with nonambiguous alleles, 385 met the 98% call rate and 5% minor allele frequency thresholds. [Mapping counts](outputs/mapping.tsv) include transversions and results for 5,000 random trios.

At each complete site we scored a conflict if opposite homozygotes appeared in the group. The full-span rule requires at least 50 positions, ten transversions, at most 1% conflicts and at most one transversion conflict. We fixed the genetic midpoint at 12.1676835 centimorgans. The [half-interval checks](outputs/halves.tsv) distinguish the two additional grids, their union, and positions available on both arrays. The latter include sites used for candidate selection. The shared-site calculation describes the allele constraints across nine people. It cannot validate the five on the markers unique to their array. The [random five-person sets](outputs/random_halves.tsv) use the same participants in each half and report the smaller conflict rate for the either-half comparison. The earlier [genome-wide array alignment](../01_founder_ancestry/README.md) missed its 0.90 correlation requirement at 0.8981. Selection, linked markers and that limitation keep these results exploratory.

We checked all 20 cross-array pairs for potential duplicates outside chromosome 7. Discordance ranged from 47.1% to 47.8% across 65,832–67,357 jointly called markers per pair. The within-Bray check used 37,134 linkage-pruned positions after excluding chromosome 7 and applying the same call-rate and frequency thresholds. We standardized genotype counts using the allele mean and expected diploid standard deviation and set missing standardized values to zero. We compared the mean and maximum of the ten pairwise similarities with 5,000 random quintets. The control screen also compared each of the 404 reference people with all 1,770 background participants at 1,000 evenly spaced chromosome 7 array markers. Minimum discordance was 40.8%, so none triggered a full comparison.

## Reproduction

Use the completed [repeated-match study](../11_repeated_haplotypes/METHODS.md), the first study's public array resources, Python 3.11 with NumPy, Matplotlib and pysam, bcftools 1.25, PLINK 1.9, Java, Beagle 5.5 and a C++17 compiler with OpenMP. Stage the [source paper](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf) under `work/BeharEtAl2013-HumBiol.pdf`. Run in this directory on the workstation. The pilot preserves its first window. The later runs reuse completed phasing jobs when input and output digests agree.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B assemble.py
python3 -B infer.py --pilot
python3 -B infer.py
python3 -B network.py
python3 -B endpoints.py
python3 -B signals.py
python3 -B compare.py
python3 -B held.py
python3 -B halves.py
python3 -B samples.py
python3 -B score.py
python3 -B analyze.py
python3 -B verify.py
~~~

The 12 first-window phasing jobs took 187 seconds together on the workstation. The compact verifier uses Python and NumPy to compare archived segments, re-enumerate groups and label allocations, check thresholds and replay the decisions. With the staged inputs it also checks every manifest digest, regenerates the predictions and subset summaries and rescores the pilot and all phasing controls. Reproducing the detector, phasing, new marker extraction and random background samples requires the commands above.
