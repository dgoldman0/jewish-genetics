# Reproduction and audit

Run the compact checks with Python 3.11 or later from this directory. Supply a local [Ancient DNA Cross-Site Kinship checkout at or containing revision a17edcf](https://github.com/dgoldman0/adna-cross-site-kinship/tree/a17edcfdd4a64b33bf849d6ce3001c61ebfd8793/03_adaptive_kinship) to verify the source code by restaging it in a temporary directory. The saved [input manifest](outputs/inputs.tsv) identifies the sequence archives and the exact analysis code. The [prior search](../02_historical_search/README.md) gives the laboratory, date and library checks, family annotations and primary publications.

```sh
python3 -B verify.py
python3 -B verify.py --method "$KINSHIP_REPO"
```

## Inputs

The [design](DESIGN.md) fixes the initial comparisons before evaluating these reads. The [extension](SYRIA_CONTROLS.md) records the first Syrian findings before the four exterior comparisons. For a fresh reconstruction use a clean checkout with both design revisions in its history and separate working storage. Retrieve the European Nucleotide Archive (ENA) run tables and materialize the historical records and pinned source code.

```sh
python3 -B fetch.py metadata
python3 -B prepare.py --method "$KINSHIP_REPO"
```

Copy the scripts, sequence.cpp, outputs/inputs.tsv, outputs/archive.tsv and work/stage to the compute directory. Set `HISTORICAL` to the workstation directory of the previous study, with the 130- and 392-person panels in work/late and work/wide and the matching work/pilot.snp map. Set `FULL_SNP` to the v66.p1 2M compatibility marker file in the manifest. This is the same GRCh37 release used to construct those panels. The program checks all three sources. Use NumPy, SciPy, pysam with HTSlib headers, G++ with C++17 support, curl and the standard Python library.

## Croatian alignments and transmission

Use a low scheduling priority and one numerical thread per worker. The scripts use up to eight transfer streams, four workers for comparisons and six for transmission simulations. The transfer script resumes completed ranges, checks whole-file digests and processes one person at a time. The count script removes a completed alignment and its index after checking the derived cache. Keep the count files for the interval and pedigree checks.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B counts.py map "$HISTORICAL" "$FULL_SNP"
nice -n 15 python3 -B reconstruct.py reference "$HISTORICAL"
for sample in I35010 I35095
do
    nice -n 15 python3 -B fetch.py "$sample"
    nice -n 15 python3 -B counts.py "$sample" "$HISTORICAL"
done
nice -n 15 python3 -B conflicts.py
nice -n 15 python3 -B reconstruct.py scan
nice -n 15 python3 -B reconstruct.py simulate
```

[Conflict counts](outputs/conflicts.tsv) report both the full set of comparable sites and the subset with available background controls. We weight positions elsewhere on chromosome 4 to match the focal distribution of depth classes in both people, transition or transversion class and use in the earlier marker panel. The final bin includes the residual 0.12 centimorgans. The original 130-person fit retained 659,652 positions. The withheld set contains other positions on the 1,145,078-marker grid. Additional positions belong only to the full compatibility map. Their genetic distances are interpolated from neighboring discovery-grid positions. The unused set combines both classes.

[References](outputs/references.tsv) show one representative per family inferred by the earlier nested algorithm or connected by archive relationships, with all six cemetery members excluded. The 45 Croatian people span mean dates of 400–1761 CE, with median 700 CE. The 45 Balkan references closest in date span 724–1502 CE, with median 936 CE. Altogether the [archive checks](outputs/single.tsv) comprise the 990 pairs of Croatian representatives plus 15 cemetery pairs. The former provide the background for simulation. They differ in time, coverage and locale and need not be unrelated at distant degrees.

The [unconstrained read scan](outputs/scans.tsv) uses the archived grid and its genetic map. The read likelihood at each eligible locus integrates over a beta frequency distribution with one half added to each reference allele count. The model requires observations of at least 14 reference alleles, two of each type, and assumes a symmetric 1% read error. Site log likelihood ratios are clipped to ±3. At the default spacing of 0.02 centimorgans the dynamic program maximizes the summed evidence for one shared copy, subtracting 10 for starting each tract and 0.05 per centimorgan. Gaps without observations break the path. The [ends](outputs/tracts.tsv) are rounded to half-centimorgan bins. The second-copy check compares a common diploid genotype against one shared copy. The sensitivity tests vary one feature at a time.

For each pedigree the simulation samples crossovers at one per Morgan and transmits parental copies through the stated number of generations. It projects zero, one or two shared copies through 128 observation profiles per state, using the actual marker spacing and depth. The primary simulation overlays additional background stretches from the archive comparisons. Separate simulations omit that sharing, lower the assumed generating error to 0.3%, restrict to transversions, change the tract penalty or sample a single allele. The first 4,096 simulated pairs form the reference for the 64-neighbor distance. The second 4,096 give a calibration distribution for the [tail fractions](outputs/fits.tsv). The four summaries are divided by 200 centimorgans, 200 centimorgans, six tracts and 40 centimorgans before taking square roots. A large tail fraction indicates compatibility with that simulation. Models overlap, and these fractions do not sum to one. The [cross-model checks](outputs/confusion.tsv) use 512 of the calibration examples per model, held out from the reference set.

## Syrian chromosome 9

The two coordinate-sorted ENA files have no submitted index. The bounded reader locates the region by probing BGZF blocks, requiring ten consecutive plausible alignment records at each boundary. It verifies HTTP byte ranges, checks gzip block integrity, reconstructs a contiguous slice with the original BAM header and confirms that it indexes in order and spans the full target. The [recorded byte ranges](outputs/ranges.tsv) and [digests](outputs/syria_sources.tsv) bind the portions retrieved. They do not verify either full Syrian alignment. Keep each person's complete range cache until analysis is complete.

```sh
nice -n 15 python3 -B regions.py bounds
for sample in syr005 syr013
do
    nice -n 15 python3 -B regions.py "$sample"
    nice -n 15 python3 -B syria.py "$sample" "$HISTORICAL"
done
nice -n 15 python3 -B syria.py summary
```

The selected window and both neighbors together span bases 38,692,692 through 98,273,305. Each comparison requires at least one read in syr005 and two in syr013. Chromosome 9 crosses a region of low marker density in the left flank. Comparisons are by observed sites within equal genetic lengths, and the two flanks are recorded separately. All four bases count, including observations at invariant sites. At each common position one read from each person gives the between-person difference probability. Drawing two distinct reads from syr013 without replacement gives the within-person probability. Sums of these probabilities are expected mismatch counts. The reported ratio divides the between-person sum by the within-person sum. The high-depth check requires six reads in syr013. Off-panel comparisons omit every autosomal target on the full 2M compatibility map. The [bins](outputs/syria_bins.tsv) use 3 centimorgans each.

## Four exterior windows

The first two comparison windows cover bases 6,959,090–19,728,716. The last two cover bases 110,204,007–126,878,536. All coordinates are one-based on GRCh37. Each pair uses the same method as the original three windows. The [regional comparison](outputs/syria_exterior.tsv) recomputes the original off-panel counts using cuts in physical coordinates and checks agreement to within one millionth of an expected mismatch. Exterior estimates pool the underlying counts before division. All 58,543 distinct positions on chromosome 9 of the public 2M compatibility map occur in the exclusion mask.

```sh
for area in before after
do
    nice -n 15 python3 -B regions.py bounds "$area"
    for sample in syr005 syr013
    do
        nice -n 15 python3 -B regions.py "$sample" "$area"
        nice -n 15 python3 -B syria.py "$sample" "$HISTORICAL" "$area"
    done
done
nice -n 15 python3 -B regional_controls.py
```

The [within-person check](outputs/syria_diversity.tsv) counts off-panel positions in syr013 with at least six reads and, among those, positions with at least two reads of each base class (A or G, C or T). It uses all eligible sites in this individual even when syr005 has zero reads. This is a descriptive measure of local variation, sensitive to depth and errors. The [range](outputs/before_ranges.tsv) and [source records](outputs/before_sources.tsv) for the first two windows are separate from the [range](outputs/after_ranges.tsv) and [source records](outputs/after_sources.tsv) for the last two.

## Return and verify

Copy only the generated output TSVs back to the study directory. Rebuild the manifest to include the final alignment and range hashes, then run the compact audit. Full raw revalidation requires regenerating the count files. The verifier checks the deposited data and computations that can be reconstructed from those tables.

The [replay record](outputs/replay.tsv) preserves the first-run SHA-256 digests of 33 tables. We repeated the Croatian interval and pedigree calculations from the counts and reference files, and the Syrian read counts and comparisons from the downloaded ranges. All 33 files matched byte for byte. The verifier checks the deposited tables against the first-run digests. A fresh run should keep this record for comparison. Different compression libraries can change the digest of a recompressed alignment even when the underlying counts agree.

```sh
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B verify.py --method "$KINSHIP_REPO"
```
