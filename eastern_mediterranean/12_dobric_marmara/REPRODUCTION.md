# Reproducing the Dobrić comparison

The [design](DESIGN.md) fixes the primary interval and conditions for follow-up. The [additional diagnostics](DIAGNOSTICS.md) record the initial scores by quarter before checking all genotype disagreements, differences outside both grids by quarter and the reference chromosomes. The [input register](outputs/inputs.tsv) gives the public accessions, versions, SHA-256 digests and file sizes.

## Sources and checks

The European Nucleotide Archive run [ERR12121239](https://www.ebi.ac.uk/ena/browser/view/ERR12121239) belongs to project PRJEB66422 and sample SAMEA114441044. We checked the submitted names, byte counts and MD5 digests against the ENA run report in [archive.tsv](archive.tsv) and the alignment against its previous SHA-256. The alignment and index together occupy 1,011,297,996 bytes. The [six read groups](outputs/groups.tsv) have the same sample and library, S26709.Y1.E1.L1, recorded for the petrous bone in Data S2. The original table supplies the age and contextual date. Its locality and the Allen Ancient DNA Resource v66.p1 annotation agree on Dobrić and grave 8. Their coordinates differ, so this study uses the published cemetery name and no point distance from Dobrić.

All three libraries used double-stranded, partially treated 1240k capture. The [archive annotations](outputs/people.tsv) passed review. Damage estimates were 18.8% for Dobrić, 10.3% for Zeytinliada and 10.1% for İznik. Mitochondrial consensus match intervals were 0.986–0.999, 0.981–0.996 and 0.995–1.000 respectively. The two reported X-chromosome contamination intervals for the male infant were 0.4–0.8% and 0.4–0.7%. The [earlier read study](../10_marmara_reads/REPRODUCTION.md) documents the Marmara source files and library checks.

We checked GRCh37 contig lengths and coordinate order. We counted chromosome 18 with the same counter used for the Marmara samples. Primary reads require mapping and base qualities of at least 30, omitting 255, trimming five bases at both ends and excluding duplicate, secondary, supplementary, unmapped and failed reads. Strict observations require quality 35, ten bases trimmed per end and gapless, unclipped alignments. A third count uses only primary fragments whose aligned spans miss every historical marker. Of 499,199 mapped Dobrić reads, 364,250 passed the primary read filters. Independent Python recounts agreed in [three 250,000-base windows](outputs/windows.tsv). On the saved grid, [11,512 confident homozygotes](outputs/orientation.tsv) with three or more unanimous reads agreed with the Dobrić calls, including 2,198 transversions. These are orientation checks on the same library.

## Scores and controls

Reproduce the [prior Dobrić result](outputs/imputed.tsv) on the European 1000 Genomes phase 3 GRCh37 reference by chromosome, position and alleles. Keep the earlier 755 common sites with frequencies from 5% to 95%, observations in both Marmara sources and no third base, then require the same read conditions for Dobrić. The direct comparison uses every retained read, including sites whose reconstructed genotypes fell below the earlier probability threshold.

At each position the source model gives the probability of the alternate allele on a proposed shared chromosome. We use the earlier [conditional model](../11_marmara_network/REPRODUCTION.md) and a symmetric 1% per-base error. For the Dobrić reads, average over the three possible genotypes. Under sharing, draw one allele from the source prediction and the other at the population frequency. Under background, draw both at the population frequency. Sum the natural logarithms of the ratios of these two likelihoods. The score can be negative, and linked sites make individual contributions dependent.

Draw five distinct donors from 503 European reference individuals per simulation with NumPy seed 1826709. Pick one phased chromosome per donor. The two simulated Marmara people receive the first copy in common and the second and third copies respectively. A simulated comparison receives either the fourth and fifth copies or the first and fifth. Simulate the actual depth at each retained site at 1% error. Score the unrelated comparison against both the original and the simulated predictions. The carrier comparison uses the simulated predictions. All three intervals use the same 4,096 draws. The higher 95th percentile of each simulated background is the 3,892nd value in ascending order. The [recovery count](outputs/calibration.tsv) uses the simulated-source cutoff alone. It omits the other follow-up requirements. This favorable model omits population structure beyond the donor panel, imputation errors, correlated damage and prior selection.

For the comparison between markers we excluded the union of 37,150 historical positions and 33,914 positions on the saved imputation grid. Compare random reads between the two people at each position and subtract the mean of their within-person difference rates using distinct reads. Each person needs at least two reads. Subtract the expected excess at the same distribution of depths and nearest-marker distances outside 38.5–70 cM. Depth bins are 2, 3–5, 6–9, 10–14 and 15 or more. Distance bins are 1–10, 11–30, 31–60 and more than 60 bases. The [control windows](outputs/controls.tsv) are nonoverlapping, aligned to each fixed interval and excluded from their own backgrounds. Count windows with an equal or lower adjusted excess. The rank fraction includes the focal interval in both numerator and denominator. A negative estimated excess is possible from sampling noise.

The [additional genotype check](outputs/calls.tsv) compares all ten unordered genotypes with 1% error divided equally among the three wrong bases, six or more usable observations per person and a likelihood margin of at least 20. Restrict to at most two observed bases. The two_bases field counts sites at which reads vary, and variable counts sites where the called genotypes retain two alleles. The reference comparison counts mismatches on fixed predictions in the earlier high-confidence imputation mask. Its better copy for a given subinterval can differ from the best copy across the whole.

## Compact verification

From a clean checkout with Python 3.11, run the following in this directory.

```sh
python3 -B verify.py
sha256sum --quiet -c CHECKSUMS.sha256
```

The verifier checks the source and result records, recalculates the simulated tails and controls, checks additive totals and the conflict record, and reconstructs the decisions. With Git history and the published Data S2 workbook in the earlier survey's ignored work directory, `python3 -B verify.py --sources` also recreates the source register and reads row 85 directly.

## Complete replay

Run `python3 -B registry.py` in the checkout. Transfer the Python files, `archive.tsv`, `work/source/`, `outputs/people.tsv` and `outputs/inputs.tsv` to an isolated GEEKOM directory. Set `cache` to the public archive root for the relative paths in the register, `infant` to the directory containing the original map and `counts` to the directory containing the two earlier Marmara chromosome counts. The production worker used Python 3.11.18, NumPy 2.4.6, pysam 0.24.1, cyvcf2 0.35.1, h5py 3.16.0, a C++17 compiler and aria2c.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B -m unittest test_depth
nice -n 15 python3 -B acquire.py
nice -n 15 python3 -B count.py "$cache" "$infant" "$counts"
nice -n 15 python3 -B run.py "$cache" "$infant" "$counts"
nice -n 15 python3 -B diagnostics.py
nice -n 15 python3 -B run.py "$cache" "$infant" "$counts" --out work/repeat
```

Acquisition reuses the four-connection downloader and its persistent control file. Restart with the same command in the same directory. Bring back only the two sets of compact tables and run `python3 -B verify.py --sources --compare work/repeat` in the checkout. Once verified, `nice -n 15 python3 -B count.py "$cache" "$infant" "$counts" --cleanup` on the worker releases only the completed alignment and index after rechecking their identities and the saved counts.

The transfer took 290.9 seconds for the alignment and 1.4 seconds for the index. The low-priority chromosome recount took 4.62 seconds with 2.02 GiB peak memory. Two complete comparisons took 7.44 and 7.51 seconds, with 1.33 GiB peak memory. They reproduced [16 tables](outputs/repeat.tsv) byte for byte. A second extraction also gave the same chromosome-count digest. The alignment and index have been released.
