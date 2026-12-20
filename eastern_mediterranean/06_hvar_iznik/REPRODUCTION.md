# Reproducing the Hvar–İznik comparison

## Compact checks

From this folder, Python 3.11 or later can check the tables, including their agreement with the original Balkan–Anatolian search. The second command also reads the frozen [Ancient DNA Cross-Site Kinship source](https://github.com/dgoldman0/adna-cross-site-kinship/tree/a17edcfdd4a64b33bf849d6ce3001c61ebfd8793/03_adaptive_kinship) in a local checkout containing that revision. It regenerates the [input manifest](outputs/inputs.tsv) in temporary storage.

```sh
python3 -B verify.py
python3 -B verify.py --method "$KINSHIP_REPO"
python3 -B verify.py --hvar "$HVAR_TABLES"
```

For the third check, set `HVAR_TABLES` to the [Hvar supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11600397.1/NIHMS2034174-supplement-Supplementary_Tables.xlsx) under its original filename. This checks the grave, the membership of the western Anatolian reference and four published population models.

The manifest binds the [design](DESIGN.md), [interval simulations](POWER.md), archived sequence file identities, sample records, references, map, earlier results and software. The [earlier audit](../05_balkans_anatolia/REPRODUCTION.md) gives the primary sources for the sample register. Both people passed the GRCh37 quality review. Hvar used Twist 1.4M capture and İznik used 1240k. Their respective [archive records](../05_balkans_anatolia/outputs/people.tsv) give damage estimates of 0.094 and 0.099 and mitochondrial consensus intervals of 0.959–0.984 and 0.992–0.999. Both are female, so the male X contamination checks are inapplicable. The two assays and the different laboratory treatments remain potential sources of variation. Neither the mitochondrial estimates nor the transversion checks measure all possible autosomal contamination.

## Reconstructing the observations

Keep the deposited tables separately for comparison. In a fresh working copy with the registered revisions in its history, obtain the European Nucleotide Archive run metadata and prepare the software.

```sh
python3 -B prepare.py --metadata
python3 -B prepare.py --method "$KINSHIP_REPO"
```

Copy the six Python scripts, `work/stage`, `outputs/archive.tsv` and `outputs/inputs.tsv` to an isolated compute directory. Set `HISTORICAL` to the [historical search](../02_historical_search/README.md) directory containing the public 392-person and 130-person panels under `work/wide` and `work/late`, and their `work/pilot.snp` map. Set `FULL_SNP` to the public v66.p1 2M compatibility marker file in the manifest. The recorded environment used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1, pysam 0.24.1 with HTSlib headers, G++ 15.2.0 and curl.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/work"
nice -n 15 python3 -B extract.py map "$HISTORICAL" --full-snp "$FULL_SNP"
for person in I33811 I14839
do
    nice -n 15 python3 -B prepare.py --download "$person"
    nice -n 15 python3 -B extract.py "$person" "$HISTORICAL"
done
```

The [two alignments and indexes](outputs/archive.tsv) total 1,388,181,646 bytes. The downloader checks the archive size and MD5, then records SHA-256 for each file. Extraction checks those digests, sequence lengths, sort order, sample names and library identifiers. It rejects unmapped, duplicate, failed, secondary and supplementary records, removes five bases at each end and requires mapping and base quality of at least 30 with 255 excluded. The marker counter and independent recount agree in six windows per person. The chromosome 14 base counter also agrees with the marker counts for both specified alleles across the chromosome and with a separate recount in two 250 kb windows. The archive agreement check requires at least 1,000 unanimous positions at depth six or greater with fewer than 2.5% disagreements. Extraction saves and verifies the count arrays, then removes the completed temporary alignment and index.

The [Hvar archive check](outputs/I33811_agreement.tsv) found 13 disagreements in 24,348 unanimous positions at depth six or greater. The [İznik check](outputs/I14839_agreement.tsv) found 141 in 164,065. At a minimum depth of ten the corresponding counts were 0 of 915 and 58 of 72,422. Hvar contributed six libraries from two identifier groups. The twelve sequencing groups for İznik all belong to a single library.

## Computation and replay

```sh
nice -n 15 python3 -B fixed.py "$FULL_SNP"
nice -n 15 python3 -B model.py "$HISTORICAL" --workers 4
nice -n 15 python3 -B fixed.py "$FULL_SNP" --out work/repeat
nice -n 15 python3 -B model.py "$HISTORICAL" --workers 4 --out work/repeat
nice -n 15 python3 -B checks.py "$HISTORICAL" --workers 4
nice -n 15 python3 -B checks.py "$HISTORICAL" --workers 4 --out work/repeat
python3 -B verify.py --compare work/repeat
```

Return the compact TSV files in `outputs` to the working copy. Run `python3 -B prepare.py --method "$KINSHIP_REPO"` again to include the verified alignment digests, then run the compact checks above. Compare the new [replay hashes](outputs/replay.tsv) with the published ones. Replay starts from the verified counts. A fresh extraction tests the sequence inputs too.

On the shared workstation the two transfers took about 10.5 minutes in total. With four low-priority workers, the interval checks took 4.3 seconds, the genome scans and pedigree fits 27.5 seconds and the additional checks 8.5 seconds. The repeat took 4.2, 27.5 and 8.4 seconds respectively. All 14 tables matched byte for byte. The temporary alignments and indexes were removed after the extraction checks. The map, verified counts, method files and repeat tables occupied about 1.7 GiB together.

### Local evidence

The original positions are half-open in centimorgans (cM). On chromosome 14 the halves are 71.5–76.75 and 76.75–82. The flanks cover 61–71.5 and 82–92.5. The exterior comprises the rest of the chromosome. At a marker with both people covered, mismatch is the probability of a difference between one random read from each person. The [marker comparisons](outputs/markers.tsv) match exterior positions by marker set, substitution class and each person's depth in bands of 1, 2, 3–5, 6–9, 10–14 and 15 or more. Only reads carrying one of the two recorded alleles contribute. A confident genotype requires at least six such reads and a likelihood ratio of at least 20 over the next genotype. Opposite homozygotes require a confident call in both people. The stricter comparison also requires depth ten.

The [off-panel comparisons](outputs/off_panel.tsv) exclude every chromosome 14 position listed in the full 2M map. Genetic positions are interpolated on the discovery map. Each covered position contributes equally, including invariant bases. Where one person has two or more reads, the within-person measurement samples two distinct reads from that person. Adjacent bases often come from the same molecules. The number of positions overstates the number of independent observations.

### Genome-wide evidence

The reconstruction uses 1,145,078 discovery positions. The extra 98,453 markers only enter the independent marker checks. Frequencies omit the two target families, the chromosome 6 region at 25–35 Mb and chromosome 8 at 7–13 Mb. Each retained marker requires at least 14 reference calls with at least two observations of each allele. The primary path uses 0.02 cM spacing, a 1% error model, per-marker log ratios clipped to ±3, half-centimorgan bins, entry cost 10, cost 0.025 per bin and an 8 cM reporting floor. Empty bins interrupt a path. The [sensitivity runs](outputs/scans.tsv) vary the reference, cost, marker type, library grouping, spacing or number of shared copies. The two-copy test compares two shared copies against one.

For [local recovery](outputs/power.tsv) only the 21 selected bins change. The simulations retain the observed flanks and apply the ordinary genome-wide caller. For [pedigree fits](outputs/fits.tsv) the simulations generate the entire genome. Each simulated pair draws a path from the [484 cross-region comparisons](outputs/single.tsv) as a proxy for additional sharing, with a separate run omitting this addition. The background paths came from one sampled allele per person. The model simulates reads at the focal depths. It does not reproduce every linkage, ancestry or laboratory effect.

Each of 31 models generates 8,192 inheritance histories. Seven observation conditions reuse these histories. The four coordinates are total length in tracts at least 8 cM and 12 cM long, count at least 12 cM and maximum length. Divide by 200, 200, 6 and 40 respectively and take square roots. The first 4,096 examples define the distance to the 64th nearest neighbor. Among the remaining 4,096 examples count those at least as distant as the observation, add one and divide by 4,097. Compatibility requires a tail of at least 0.05. Repeated identical summaries can give large ties. Consult the [frequency of zero calls](outputs/recovery.tsv) and [cross-model results](outputs/confusion.tsv) alongside each tail. The latter use 512 examples per model held out from the reference half. The six [positive comparisons](outputs/controls.tsv) use archive alleles and the focal simulation calibration. Differences in coverage limit comparisons of exact degree.

The [secondary checks](CHECKS.md) followed the first replay of the 12 primary tables. The two added tables preserve the [individual conflicting calls](outputs/conflicts.tsv) and the [control-specific simulations](outputs/matched.tsv). The latter reproduce the original archive paths and use the pinned method's single-allele calibration at each control pair's own markers. The comparison labels come from the [historical register](../02_historical_search/outputs/people.tsv). The two Hvar pairs have recorded ranges of second to third degree and second degree respectively. The original models, control fits and study interpretation criteria remain fixed.
