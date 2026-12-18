# Methods and reproduction

## Evidence and quality control

The [design](DESIGN.md) registered the hypotheses, the primary comparisons and their thresholds before scoring. The [window procedure](WINDOWS.md) specified the local test after the genome-wide analysis and before the scan. All tests reuse public samples. The measurements overlap with earlier studies in this repository.

The [AADR roster](outputs/aadr.tsv) gives the source publication, locality, assay, assessment, date, family annotations, damage and available contamination statistics for each of 572 public records. Of these, 418 are present-day diploid genomes and 154 are ancient records, including three technical alternatives. We used the [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) v66.p1 2M compatibility release on GRCh37 and its 1240k annotations. We verified the marker order and 115 overlapping rows against the previous Erfurt extract. All source hashes appear in the [manifest](outputs/inputs.tsv).

For each new ancient sample we checked the recorded date, coverage, family field, assay and release assessment. Additional medieval European comparisons use central dates from 450 to 1450 CE. Wide dating intervals remain visible. The [previous roster](../02_eastern_ashkenaz/outputs/roster.tsv) supplies the correction for Polish burial PCA0426 and the stricter subset of 17 Polish individuals. We kept the AADR warnings, including low damage values in treated libraries. A missing contamination metric supplies no quantitative bound. We used release assessments and the published Tàrrega filters, without re-estimating contamination from raw reads. Capture and shotgun panels can differ systematically even on transversions.

Norwich SB605 and SB676 pass the release assessment. The sensitivity analysis adds SB696. Only transversion comparisons inform the Norwich interpretation. For Tàrrega, [Pallarés-Viña et al.](https://www.mdpi.com/2073-4425/17/3/358) describe their deamination and contamination criteria. The [seven selected people](outputs/tarrega.tsv) have first-base damage rates from 7.07% to 14.01% in the earlier read audit. Their merged and capture-only calls come from public project PRJEB107193. The [archival study](../../tarrega_erfurt_kinship/06_historical_archival_cross_check/README.md) provides the burial contexts.

The [modern array roster](outputs/modern.tsv) identifies each participant by zero-based row in the [Behar et al. panel](https://rosenberglab.stanford.edu/papers/BeharEtAl2013-HumBiol.pdf). Regional suffixes follow the earlier project classification. The French label cannot distinguish descendants of medieval northern French Jews. Of 1,145,078 unique non-palindromic autosomal positions, 155,282 match the array by chromosome, position and allele pair after strand reconciliation. Allele-frequency correlations between panels were 0.989 for French and 0.969 for Han ([alignment](outputs/alignment.tsv)). Some reference individuals can occur in both releases. These correlations check allele orientation.

## Estimation and uncertainty

At each locus we average the observed allele counts, with each person contributing equally when called. The single observed allele of an ancient person counts as a frequency of zero or one. At a given comparison we retain sites called in all required groups and the relevant sensitivity selections. Different comparisons can have different masks. Each direct comparison of two European models uses their intersection.

For a target T, a baseline B and a reference pair A and C, we calculate the mean of (T − B)(A − C) across loci. The corresponding donor vector substitutes the donor for T. With Erfurt-ME as B and Basque as C, the fitting vector has five entries, using French, Sardinian, Bedouin B, Adygei and Kalash in turn as A. We minimize the sum of squared deviations between target and prediction, with nonnegative weights summing to one. The one-donor solution is the ratio of the target–donor dot product to the squared length of the donor vector, limited to the unit interval. The external three-source models evaluate the interior solution and all three edges of the triangle.

Orcadian, Palestinian and English comparisons against Basque provide validation. We require the largest absolute standardized error to stay below three, a positive European weight on both marker sets for the two-source models and at least 20,000 transversions. The [European decisions](outputs/europe_gates.tsv) give the western check separately from the broad and more specific eastern contrasts. For the latter we require a positive residual of at least three standard errors on all markers and two on transversions for both Han–Karitiana and Han–Papuan. The two marker sets overlap. We treat the second as a damage check.

Each jackknife replicate deletes one chromosome-specific 5 cM block and refits the weights. For N sites in B occupied blocks, block sizes n and differences d between leave-block-out and full estimates, the variance estimate is the sum of (N/n − 1)d² divided by B. The figures use 1.96 standard errors on either side of the estimate except at the constrained zero. Uncertainty conditions on these samples, the choice of references and their date assignments. Genetic position is in centimorgans. In the [block table](outputs/poland_blocks.tsv), the code equals 1,000 times the chromosome number plus the zero-based block index within the chromosome.

The [community comparisons](outputs/communities.tsv) report weights in source order. The first background uses modern Tuscan and Druze samples plus medieval Poles. The second uses medieval Tuscany, the Bronze Age Levant and medieval Hungary. The [community decisions](outputs/community_gates.tsv) retain all sample-size and validation failures. The full grid uses a target-specific mask shared by both backgrounds and that target’s sensitivity selections. The array grid requires calls across the living and medieval groups. The additional modern-only grid relaxes the medieval target requirement. In [neighbour comparisons](outputs/neighbours.tsv) the direct rows compare allele frequencies between the two named groups. The fitted rows allow a contribution from Poland to the second group to predict the first.

## Geographic resolution

We alternated names in roster order to [split each proxy](outputs/proxy_split.tsv) into training and test people. The release label for Jinan includes Shang, with some individual date intervals extending into the Common Era. The sample represents the locality. We projected each proxy onto the five fitting axes and removed its fitted Polish direction, just as for Erfurt-EU. The remaining eight coordinates compare Han, Yakut, Oroqen, Dai, Finnish, Hazara, Karitiana and Papuan with Mbuti. The [profiles](outputs/profiles.tsv) give the resulting vectors. The [covariance](outputs/noise.tsv) comes from the Erfurt residuals after refitting the European weight in each block deletion.

For each candidate we minimize the squared distance weighted by the inverse covariance, allowing up to 10% from that proxy subject to nonnegative background weights. The gain measures the improvement over zero. The 95th percentile of the largest gain among five candidates in 20,000 zero-addition draws sets the cutoff. Separate null draws gave false-positive rates of 4.40% and 5.07%. In each alternative we replace a share of the fitted two-source prediction by the test individuals’ vector, refit the European share and add correlated Gaussian noise. The [confusion counts](outputs/recovery.tsv) give outcomes for 10,000 draws per scenario and marker set. These are simulations of allele-sharing statistics. They assume fixed noise across doses and do not model historical recombination.

The [additional paired geographic fits](outputs/exploratory_geography.tsv) compare all seven alternatives with Poland. Within each pair the markers and proxy split stay fixed. Each background has its own fitted noise covariance and simulated cutoff. The signed slopes retain information below zero and above the cap. Paired errors on signed differences refit both western projections with the estimated covariance metrics held fixed. For Poland and Vologda both Jinan slopes lie inside the allowed interval. The other exploratory checks cover the change from the previous marker mask, the two latest Shekshovo dates, the effect of each donor on identical sites, the modern-only grid and the [local calibration](CALIBRATION.md). The extra comparisons quantify sensitivity to choices made in the main analysis.

## Individual and window tests

The [individual table](outputs/individuals.tsv) records odd and even chromosome scores separately. The Polish coordinate in the Tuscan–Druze–Polish projection remains signed for correlations to preserve differences near zero. The four unadjusted contrasts use the Tuscan sample as baseline. The adjusted contrasts subtract the constrained three-source fit. We average the two cross-chromosome correlations, then permute people 10,000 times, preserving the paired response scores for each person. The [results](outputs/inheritance.tsv) retain both directions and the two-sided probability for each family choice. These nominal probabilities share observations across tests.

The [primary window search](outputs/windows.tsv) compares the highest score for each person with coverage-matched control maxima. Its [rotations](outputs/maxima.tsv) reuse the same 80 or 118 people. The conservative correction across targets has minimum attainable probabilities of 32/81 and 108/119. The [alternative search](outputs/broader_windows.tsv) repeats the same procedure with different reference contrasts. The [original peaks](outputs/peak_checks.tsv) receive a separate check at their original coordinates. One alternative peak among the medieval people occurred in ROQ4 at 20–25 cM on chromosome 8. The corrected probability was 0.395 and the alternative screen recovered zero artificial substitutions. Each substitution tests one eligible window, and the same donor alleles recur across masks. Recovery counts are diagnostics of the search under these conditions.

## Reproducing the results

From this directory run `python -B verify.py` with NumPy to audit the compact tables against the earlier records. Run `python -B figure.py` with Matplotlib for the two figures. The calculation used Python 3.13.18 and NumPy 2.5.5 on the workstation. The offline check used Python 3.13.7 and NumPy 2.3.3. Figure generation used Matplotlib 3.10.6.

For a complete rebuild, stage the 2M individual file, 1240k annotation file and compressed individual-major genotype file named in the manifest inside the ignored `work/` directory on the workstation. Place the SNP file, the three Behar files and the public population map under `PUBLIC`, with the Tàrrega extract at `PUBLIC/aadr_cache/roquetes_11_called.npz`. The two prepared public inputs must match the hashes in the [earlier manifest](../../medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/inputs.tsv). The script streams the genotype archive with Zstandard. The following commands assume the repository layout and a shell variable pointing to that public input directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
cp ../02_eastern_ashkenaz/{prepare.py,tables.py,outputs/roster.tsv} work/
cp ../01_sepharad_diaspora/outputs/burials.tsv work/
cp ../../medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/inputs.tsv work/
nice -n 15 python extract.py "$PUBLIC"
for script in europe benchmark communities geography source_check inheritance windows
do
    nice -n 15 python "$script.py" || exit 1
done
nice -n 15 python windows.py --broader
nice -n 15 python replay.py
```

The replay verifies the saved genotype and grid hashes, reruns the calculations in a temporary directory and compares all 23 analysis tables byte for byte. On the study workstation it took 50 seconds and peaked at 2.52 GiB of resident memory. The offline verifier also reconstructs the main Polish estimates and errors from block sums, checks the earlier benchmark, recomputes geographic fit improvements and individual correlations, and audits the window thresholds.
