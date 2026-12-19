# Methods and reproduction

## Evidence and scope

The [original design](DESIGN.md) uses independent simulated histories to test dating power before comparing predictions with the observed joint distribution. The Italian Jewish–Ashkenazi sample, its 56 matches and the earlier result at 12 centimorgans were already known. The [additional tests](FOLLOWUP.md) respond to the observed failure of the first four models and have exploratory status.

The [Behar et al. panel](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf) supplies ten Italian Jewish and eighteen Ashkenazi participants. These are the same modern comparisons as in the [earlier public search](../../medieval_jewish_diaspora/06_italian_ashkenazi/METHODS.md). The Erfurt-ME subgroup in [Waldman et al.](https://doi.org/10.1016/j.cell.2022.11.002) supplies twelve people. The model treats this group as a medieval sample from the branch ancestral to modern Ashkenazim. Substructure, subsequent mixture and contributions from unsampled populations can violate that assumption. The sample does not represent every medieval Jewish community.

The [burial records](outputs/burials.tsv) reproduce dates, capture assays, damage flags, mitochondrial concordance and available contamination estimates from [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). All twelve pass the release assessment and have no recorded close-relative flag in the selected group. The single-assay analysis drops I13863 and I14741 with combined 1240k and Twist capture. Direct transversion tests address susceptibility to damage. The simulations draw one common Erfurt year in 1301–1389 CE, the intersection of the twelve released date intervals. This treats them as contemporaries and understates individual date uncertainty.

## Measuring the six comparisons

The [public manifest](outputs/inputs.tsv) identifies each input by accession and SHA-256. The search uses 94,891 linkage-pruned markers on GRCh37. Ancient dosages use the highest GLIMPSE2 genotype probability if at least 0.90. We align a further 97,897 marker positions to the AADR grid and orient alleles against the imputation reference where possible. The [orientation audit](outputs/orientation.tsv) compares each person's confident homozygotes with directly observed alleles overall and at transversions. These two measurements derive from overlapping sequence data.

All comparisons use the [same diploid segment finder](../../medieval_jewish_diaspora/04_sepharad_segments/scan.cpp), the same map and frequencies pooled across 325 modern samples. The alternate estimator shrinks each group's allele frequencies toward the pooled value with weight equivalent to 20 chromosome copies, then averages the two group estimates. The [candidate table](outputs/segments.tsv) records the 8-centimorgan search and the check at additional sites. Acceptance requires at least 75 jointly called check markers and at most 1% opposite homozygotes. The primary modern cross-community and within-Ashkenazi calls reproduce the earlier intervals and marker counts. The new common search can differ from the earlier ancient searches, which used other screening rules.

For each mixed pair, at additional sites with an observed medieval allele, we subtract the average agreement in other modern members of the same group from the matched person's allele agreement. A heterozygous genotype contributes half an agreement. We pool the differences over callable sites and repeat on transversions. Each segment contributes to the [observed summary](outputs/observed.tsv) for its pair. Sites and pairs can be correlated.

### Length calibration

We used phased chromosomes from 40 CEU and TSI participants in the 20130502 GRCh37 release of the [1000 Genomes Project](https://doi.org/10.1038/nature15393). On chromosomes 1, 6, 12 and 22 we placed copies of known length at random map positions, 125 trials per chromosome for each of 16 lengths from 4 through 40 centimorgans. Each trial draws two different individuals, a source chromosome and a recipient copy. We retain the recipient's other chromosome. Each comparison uses the same reference pair before and after insertion. The missing-call patterns come from random pairs of modern, mixed or medieval samples, using the same individuals at both marker sets.

A recovered call must overlap at least half the inserted interval and pass the same additional-marker screen. Retain the call with the largest overlap. The [per-chromosome counts](outputs/calibration.tsv) give 500 trials for each length and mask, and an equal number of background checks at the same places. The [pooled response](outputs/recovery.tsv) maps the true lengths to observed bins with lower bounds 8, 10, 12, 16 and 20 centimorgans. The calibration measures missingness and imperfect endpoints on the reference haplotypes. It omits confident imputation errors, possible ancestry-dependent biases and false matches outside the tested intervals.

## Population histories

Calendar years are uniform within each specified period. The reference is 2000 CE with a uniform 25–30 years per generation. We round times to the nearest generation. Lineages on distinct branches cannot coalesce until they enter the same population. Two lineages sharing a branch coalesce in a generation with probability 1/(2N), where N denotes diploid effective population size. In the exchange model we choose one direction at random for the whole simulated panel. Tracing backwards, every eligible lineage changes branch independently with the same probability, uniform from 0.05 to 0.35 for each panel. The pulse is instantaneous. Continuing exchange across many generations, multiple sources and asymmetric demographic histories may produce other distributions.

The following effective sizes vary independently on logarithmic scales. They define sensitivity ranges, with no intended interpretation as census estimates.

| Parameter | Italian branch | Ashkenazi branch |
|---|---:|---:|
| Present size | 3,000–50,000 | 20,000–200,000 |
| Size during contraction | 200–3,000 | 100–1,000 |
| Earlier branch size | 500–5,000 | 500–5,000 |

The shared ancestral size varies from 100 to 5,000. For both branches we draw the recent edge of the contraction from 21–25 generations ago and the earlier edge from 31–36 generations ago. Forward in time each branch grows exponentially from the recent edge to its present size. The common population replaces branch-specific sizes at the separation date. The fixed-background check uses geometric midpoints for sizes and midpoints for timing and dispersion. The period and transfer parameters under test still vary.

### From common ancestors to observed segments

The calculation builds on [the earlier length model](../../medieval_jewish_diaspora/06_italian_ashkenazi/histories.py) and the principle of accounting for sample age in [time-transect segment analysis](https://academic.oup.com/genetics/article/229/3/iyae212/7978934). The implementation is specific to these hypotheses. For a coalescence t generations ago and sample ages a and b, the total expected crossover count per Morgan is r = 2t − a − b. For each chromosome of length L Morgans, the expected count of segments at least x Morgans long per chromosome-copy pair, conditional on this coalescence time, is

$$
\mathbf{1}_{L>x}\exp(-rx)\,[1+r(L-x)].
$$

We sum over 22 autosomes, difference the cumulative counts at midpoints between calibration lengths, apply the observed bin probabilities, and multiply by four copy pairs per diploid pair. True lengths below 3 centimorgans make no contribution. The final bin uses the 40-centimorgan calibration. We sum over the first-coalescence distribution through 300 generations. A separate implementation in the verifier advances branch membership one generation at a time and checks the matrix calculation.

The simulated counts in each pair and length bin are Poisson with a shared multiplier for each individual and a separate multiplier for the pair. Each multiplier has a gamma distribution with mean one. Coefficients of variation range from 0.10 to 0.85 for individuals and 0.10 to 1.10 for pairs, drawn uniformly per panel. This creates heterogeneity, shared participant effects and zero-match pairs. It approximates endogamous sharing through changing effective sizes and correlated counts. It does not simulate full pedigrees, multi-person chromosome clusters, overlapping calls or the caller's response to adjacent true tracts.

## Training, power and fit

For each of four histories, 1,800 independent training and 1,200 independent test panels contribute to each main test. For the length-only comparison we sample exactly 56 cross-community lengths from each model's normalized expected distribution. This diagnostic forces the same count even in histories where such counts are rare. The panel comparisons use their own generated counts. For each of six pair types, the features are the five bin counts, pairs with any match, individuals with any match and maximum number of matches involving one individual. We take the logarithm of one plus each value.

The classifier uses 128 random-forest trees, a minimum leaf size of ten and the square root rule for candidate features. Binary tests restrict the four-class scores to the two candidates. We check a shuffled test label and an explicit known-class input. [Wilson intervals](outputs/power.tsv) summarize finite simulation uncertainty. The [paired improvement](outputs/gain.tsv) uses a normal interval on the difference in correctness for the same test panels. Neither interval accounts for uncertainty in the model families.

For each family, standardize by the training standard deviations across families. A panel passes the [fit check](outputs/fit.tsv) when its Euclidean distance to the tenth-nearest training example in that family is no larger than the 95th percentile of corresponding test distances. This diagnostic is sensitive to rare bins. A stable classifier ranking among poor fits cannot justify assigning a period. Person omissions and capture restrictions use simulated panels of the reduced sizes. Chromosome omissions perturb the measurements against the full-genome forecast. Alternate frequencies retain the pooled calibration, so the sensitivity analysis also reflects changes in detection. A loss test independently reduces expected detected counts by 25% per medieval person. The long-segment check drops lengths below 12 centimorgans.

The [exploratory model](FOLLOWUP.md) uses a contraction lasting one to six generations starting 24–29 generations back as counted from the present. Between that event and the present it uses a separate growth baseline of 700–3,000 on the Italian branch and 1,500–10,000 on the Ashkenazi branch. The additional transfer in 1450–1750 CE applies only to modern lineages at that time. Sampled Erfurt lineages enter the calculation after this event when tracing backwards. The other four histories share the modified background. The [five-way tests](outputs/tail_power.tsv) and pooling of the last three bins retain the original training and test sizes per history.

## Reproduction

Run the compact checks here with Python 3 and NumPy. Matplotlib regenerates the figure. The full calculation requires the [earlier modern arrays and map](../../medieval_jewish_diaspora/04_sepharad_segments/METHODS.md), the archived GLIMPSE2 genotype files, public phased reference sequences, bcftools, a C++17 compiler with OpenMP and the inputs in the manifest. The workstation used Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, h5py and scikit-learn 1.7.2. The latter can be installed in the active environment or in the study's untracked `work/pydeps` directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B prepare.py
python3 -B calibrate.py
python3 -B pilot.py
python3 -B power.py
python3 -B measure.py
python3 -B fit.py
python3 -B follow.py
python3 -B analyze.py
python3 -B verify.py
```

The six workstation programs from preparation to the exploratory tests took about 81 seconds together, excluding the small pilot. The largest individual peak memory measurement was 375,000 KiB. A second run reproduced all 22 workstation tables byte for byte. The compact verifier checks the available input hashes, reconstructs the pair summaries and sensitivity selections, tests the length and coalescence equations and replays the decision from saved results. Retraining requires the full commands.
