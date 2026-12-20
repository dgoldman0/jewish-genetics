# Reproducing the chromosome 19 comparison

The [primary design](DESIGN.md) fixes the original 30 centimorgans (cM), the test on the 22.0015 cM Erfurt interval inside it, and the genome-wide pedigree comparisons. The [additional comparison](SUPPLEMENT.md) splits the reconstructed markers according to whether the man in grave 5 had a published call. It followed the initial ranking. The [input register](outputs/inputs.tsv) identifies the code, maps, archive alignments, workbooks and earlier results.

## Check the compact record

Use Python 3.11 or newer in this directory. The first command checks the tables, matching samples, archive files, earlier calls, fixed intervals, control identities, simulations, ranks and repeat digests against the deposited record.

```sh
python3 -B verify.py
python3 -B test_transfer.py
sha256sum -c CHECKSUMS.sha256
```

For a check against the two Git histories, set `KINSHIP_REPO` to a checkout of [Ancient DNA Cross-Site Kinship](https://github.com/dgoldman0/adna-cross-site-kinship/tree/a17edcfdd4a64b33bf849d6ce3001c61ebfd8793/03_adaptive_kinship) containing the specified revision. The first command below verifies the inputs in a temporary directory. To check the historical context directly, set `WALDMAN` and `LAZARIDIS` to the original workbooks and `AADR` to the v66.p1 public annotation file listed in the register. The second and third commands stage the frozen sources and compare the three burials to sheet 1 of each publication and to both historical surveys.

```sh
python3 -B verify.py --method "$KINSHIP_REPO"
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B verify.py --workbooks "$WALDMAN" "$LAZARIDIS" "$AADR"
```

## Recreate the observations

Keep a separate copy of the deposited tables. To recreate the inputs in a clean working copy, run the following commands in order.

```sh
python3 -B prepare.py --metadata
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B context.py "$WALDMAN" "$LAZARIDIS" "$AADR"
```

Copy the Python files, `work/stage`, `outputs/archive.tsv` and `outputs/inputs.tsv` to a dedicated compute folder. The [historical search](../02_historical_search/README.md) supplies `HISTORICAL` with its public panels in `work/wide` and `work/late` and the map in `work/pilot.snp`. Set `FULL_SNP` to the full v66.p1 2M compatibility marker file. Set `ERFURT_H5` to the 32-person chromosome 19 HDF5 file from the [earlier imputation](../../tarrega_erfurt_kinship/03_diploid_imputation_ancibd/README.md). This last file contains the two Erfurt genotypes and excludes the woman from Zeytinliada. Its digest and the earlier interval coordinates must match.

The main interpreter used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1 and pysam 0.24.1 with HTSlib headers. Set `H5_PYTHON` to the interpreter with h5py for the Erfurt reconstruction. That step used Python 3.11.18, NumPy 2.4.6 and h5py 3.16. The workflow uses G++ 15.2.0, curl for metadata and aria2 1.37.0 for data. Set `ARIA2C` to the executable if it is outside the search path.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/work"
nice -n 15 python3 -B extract.py map "$HISTORICAL" --full-snp "$FULL_SNP"
nice -n 15 "$H5_PYTHON" -B template.py "$ERFURT_H5"
for person in I13870 I14820 I14741
do
    nice -n 15 python3 -B prepare.py --download "$person"
    nice -n 15 python3 -B extract.py "$person" "$HISTORICAL"
done
```

The six [European Nucleotide Archive files](outputs/archive.tsv) total 1,629,467,641 bytes. The downloader runs one HTTP transfer at a time, with up to four connections and a five-second checkpoint interval. Keep the data file ending in `.part` and its `.part.aria2` control file together. Rerun the same loop after an interruption. The apparent file size can include gaps. Completion requires a successful exit, a cleared control file, the expected size and the archive MD5. The program calculates SHA-256 before renaming the data file. Both Erfurt alignments must also match the earlier study. The offline transfer tests simulate an interruption, an outstanding control file, a process failure and bad data.

Extraction verifies GRCh37 contigs, sample and library names, sort order, and independent recounts of six windows. The chromosome 19 counter must agree at the panel alleles across that chromosome and at every base in two 250 kb windows. The final checks compare unanimous calls to the public archive and read the saved count arrays back before releasing the temporary alignment and index. On a restart the program checks the source register and both count array digests before skipping an extracted person.

The initial retrieval of I13870 and part of I14820 used the earlier eight-worker HTTPS range reader. Following repeated interruptions, the four-connection HTTP downloader resumed from a new file containing the contiguous 620,639,534 bytes of I14820. Fragments beyond the first gap were kept separately. The deposited downloader uses the four-connection procedure throughout. The checksums identify the full files used in the analysis.

All three samples pass the [archive review](outputs/burials.tsv). The focal pair used 1240k capture. The second Erfurt individual has a combined 1240k and Twist record. The run metadata list three libraries. All four libraries in the alignment header for `I14741_v56.0` match the [public annotation](outputs/libraries.tsv), which also lists the earlier E1 library. Each person contributes once. The read filters exclude unmapped, duplicate, secondary, supplementary and failed records. They require mapping and base quality of at least 30, exclude the missing value 255 and trim five bases from each end. Unanimous calls at depth three require at least 1,000 comparisons and under 2.5% disagreement. The tables also give depth six and ten. The recorded mitochondrial consensus intervals and the male X estimates address particular forms of contamination. They leave uncertainty in the autosomal reads.

## Run and repeat

```sh
for dest in outputs work/repeat
do
    mkdir -p "$dest"
    nice -n 15 "$H5_PYTHON" -B template.py "$ERFURT_H5" --out "$dest"
    nice -n 15 python3 -B fixed.py "$FULL_SNP" --out "$dest"
    nice -n 15 python3 -B model.py "$HISTORICAL" --workers 4 --out "$dest"
    nice -n 15 python3 -B checks.py "$HISTORICAL" --workers 4 --out "$dest"
    nice -n 15 python3 -B copy_test.py "$HISTORICAL" --out "$dest"
    nice -n 15 python3 -B triangle.py "$HISTORICAL" "$FULL_SNP" --out "$dest"
done
python3 -B verify.py --compare work/repeat
```

Return the compact tables to the working copy. Regenerate the manifest and identify the highest-ranked regional comparison in the source workbook.

```sh
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B context.py "$WALDMAN" "$LAZARIDIS" "$AADR" --identify-peer
python3 -B verify.py --method "$KINSHIP_REPO" --workbooks "$WALDMAN" "$LAZARIDIS" "$AADR"
```

The [two executions](outputs/replay.tsv) matched byte for byte on all 20 analysis tables. The repeat starts from the verified counts. It includes the projection from imputed genotypes and reuses the earlier imputation and the original public survey panels.

Retrieval and extraction of all three people took about 17 minutes on the shared workstation, including time lost to interrupted transfers. After the switch to four connections the I14820 alignment resumed automatically after a stall at 93.5% and finished in 180 seconds from the saved prefix, including the retry. I14741 took 70 seconds for the full alignment. The index files took another 14 and 10 seconds respectively. The focal genome and pedigree calculation took 25.7 seconds with four low-priority workers, the matched controls took 8.1 seconds, and the fixed interval and three-person calculations added about 7 seconds. One full pass from the counts took about 41 seconds. The largest measured analysis process used about 1.55 GiB. The saved counts, map, staged files, repeat tables and preserved range fragments occupied 2.1 GiB.

## How the tests differ

### Reading the fixed interval

The original interval runs from 53.5 to 83.5 cM. The midpoint is 68.5 cM. The exterior excludes the interval and its two 30 cM flanks. Positions in cM include the lower boundary and omit the upper one. At each variable [marker](outputs/markers.tsv) we calculate how often two reads, one drawn at random from each person, would disagree. We compare exterior sites of the same marker set and substitution type, matching each person's depth in bands of 1, 2, 3–5, 6–9, 10–14 and 15 or more. Only the two specified alleles enter these counts. A diploid genotype requires at least six reads and a likelihood at least 20 times that of the next genotype. The stricter check requires ten reads. A count of zero opposite homozygotes is informative only where both genotypes can be called.

The [other positions](outputs/off_panel.tsv) exclude every chromosome 19 base listed in the full 2M map. We interpolate genetic positions on the discovery map and give each covered position equal weight, including invariant sites. Within a person we sample two distinct reads when available. The [three-person comparison](outputs/joint_bases.tsv) uses sites covered in all three people at once. Several bases can come from one molecule. The site counts therefore exceed the number of independent observations.

### Detecting stretches and simulating recovery

The discovery grid contains 1,145,078 markers. An additional 98,453 enter the marker checks. We omit the two focal families from the frequency calculation and exclude 25–35 Mb on chromosome 6 and 7–13 Mb on chromosome 8. Each marker needs at least 14 reference calls and two observations of each allele. The primary [reconstruction](outputs/scans.tsv) uses 0.02 cM spacing, a 1% error model and per-marker log likelihood ratios limited to ±3. A stretch pays an entry cost of 10 and a cost of 0.025 per half-centimorgan bin. An empty bin interrupts the stretch. Only stretches of at least 8 cM count. The two-copy comparison measures evidence for sharing both copies relative to one.

For each [recovery experiment](outputs/power.tsv), we replace only the 60 bins in the original interval, keeping the observed flanks and marker depths. Allele frequencies are sampled from the observed reference counts with half a count added to each allele. The simulation generates reads with either one shared copy throughout or background alone. Each combination of reference set and marker class has 2,048 replicates per state. Full recovery requires a reconstructed path through every bin. The 8 cM and half-length columns count the sum of called bins inside the interval. The score sums contributions from occupied bins. Simulations omit correlations between neighboring marker alleles, so they measure sensitivity under these assumptions.

### Testing the Erfurt alleles

We use both physical endpoints of the earlier Erfurt segment at 32,631,274–48,486,060 base pairs on GRCh37. For [each assigned allele](outputs/template.tsv), both imputed genotypes need probability at least 0.99 and the external minor allele frequency must reach 5%. A homozygote in either person determines the only possible shared allele. Conflicting homozygotes and pairs of heterozygotes give no assignment. Projection requires identical allele pairs at a unique position, excluding strand-ambiguous pairs. The [read check](outputs/training_reads.tsv) retains an assignment if at least one homozygous trainer has unanimous matching reads without other bases and neither homozygous trainer has unanimous opposing reads. We also report the subset with support from both. The trainer scores reuse the data behind the assignments.

The [single-copy test](../../chr10_carriers/DESIGN.md) compares the woman with 44 Anatolian representatives. Each score uses the 43 mixed references outside the three families, excluding the comparison person's family too. The matching frequency combines observed matches with ten prior observations at the external frequency. For that frequency `f` the background probability is `q0 = 0.01 + 0.98 f` and the one-copy probability is `q1 = (0.99 + q0)/2`. Each typed position contributes the log ratio of the two probabilities for the observed outcome. For reads we average the matching and opposing contributions by their measured fractions. The [normalized score](outputs/copy_scores.tsv) subtracts the background expectation and divides by the difference between the two expectations. Its model expectations are zero and one.

We rank normalized scores only with at least 200 typed sites, 40 transversions and 20 sites per genetic quarter. The archive ranks compare like observations. Ranks for read fractions use the same archive peers and are descriptive. This local comparison uses regional representatives in place of the wider chromosome 10 study's ancestry and assay matching. The two archives and the read counts can include the same molecules. Shared markers, linkage and prior selection limit independence. The [pairwise paths](outputs/edges.tsv) use a common three-family exclusion for all three edges.

### Pedigree calibration

The simulation panel covers background, direct descent, full and half collateral relationships through degree seven, and ten combinations of two full collateral connections. Each of the 31 models supplies 8,192 inheritance histories under seven observation conditions. The primary condition adds a proxy for background sharing from one of [484 western–Anatolian pairs](outputs/single.tsv), formed by crossing 22 representatives per region. The archive simulations reuse empirical scores outside inherited stretches. Read simulations apply the measured depths and sample observations from banks of 128 profiles per state and condition. The histories recur across conditions.

We use total length in stretches of at least 8 and 12 cM, count of stretches at least 12 cM and longest length. We divide those four values by 200, 200, 6 and 40 and take square roots. The first 4,096 examples define the distance to the 64th nearest neighbor. The [compatibility tail](outputs/fits.tsv) counts how many of the remaining 4,096 are at least as distant as the observation, adds one and divides by 4,097. Values of at least 0.05 count as compatible. Ties can dominate, especially with [zero calls](outputs/recovery.tsv). The [cross-model check](outputs/confusion.tsv) uses 512 cases per model held out of the reference half. These are measures of model fit under simulated conditions. They give no posterior probabilities of kinship.

The [control comparisons](outputs/controls.tsv) first use the focal pair's calibration. The [matched checks](outputs/matched.tsv) repeat the relevant models for each documented family with its own coverage and frequency estimates. The Tàrrega–Erfurt pair supplies a sixth detection comparison. Pedigree models use genetic transmissions alone. Dates and burial contexts independently limit which genealogies are plausible.
