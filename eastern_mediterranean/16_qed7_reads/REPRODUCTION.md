# Reproducing the Erfurt read pilot

The [read protocol](DESIGN.md) was recorded in `0cb76b0` before scoring. The [depth projection](PROJECTION.md) was recorded in `d596d90` during the QED-7 alignment and before the read comparison. The earlier [marker audit](../15_qed7_erfurt/README.md) reports how the two original windows were selected.

## Compact verification

Run `python3 -B verify.py` in the study directory with Python 3.11 or later. The audit checks the [input register](outputs/inputs.tsv), archive totals, identity comparison, reads, nonoverlapping halves, controls and forecast bounds. It sums the [filter contributions](outputs/filters.tsv) back to the scores and checks the [read depths and fragment ends](outputs/influence.tsv) at the most influential lost sites. It reconstructs the [decisions](outputs/interpretation.tsv) and [costs](outputs/budget.tsv) from the compact tables. It uses the saved measurements. Recounting the reads requires the public inputs.

Three numerical tests passed on the compute host. They checked the likelihood against explicit enumeration, the linked chromosome simulation against synthetic data and the order of the two people's reads against direct indexing. Repeating the analysis from the saved counts and QED-7 alignment reproduced the six numerical tables below byte for byte. The replay reused the original alignment and count files.

The later [control coverage calculation](CONTROLS.md) uses the same pilot inputs. Run `"$PY" -B supply.py "$PRIOR" "$BCF" "$POP" --out work/replay` with the variables defined below to generate `supply.tsv` and `availability.tsv`. This independent enumeration must reproduce all 25 observed joint site counts. It needs no further samples.

## Source records

[Haber and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/) link QED-7 at Qornet ed-Deir to [European Nucleotide Archive sample ERS3189338](https://www.ebi.ac.uk/ena/browser/api/xml/ERS3189338). The [experiment](https://www.ebi.ac.uk/ena/browser/api/xml/ERX3238088) identifies library NT1254809F. The [run record](https://www.ebi.ac.uk/ena/browser/api/xml/ERR3210477) supplies the file name and MD5. The sample title and multiplex identifier match the raw header. This run has the fewest bytes among the seven entries for this sample. All 90,891 slices in their verified indexes have reference identifier −1. The deposited runs therefore require alignment to obtain chromosome 3.

The [Lebanese sample record](../14_independent_search/outputs/lebanon.tsv) retains the published 237–389 CE and archive 246–405 CE dates, source mean nuclear depth of 1.55× and estimated mitochondrial contamination of 0–2%. The archive lacks a damage estimate. The published depth concerns the full sample. It cannot stand in for the coverage of one lane. [Waldman and colleagues](https://doi.org/10.1016/j.cell.2022.11.002) report I14741 in the Erfurt cemetery study. We use the combined 1240k and Twist capture record, [directly dated to 1285–1389 CE](../07_erfurt_zeytinliada/outputs/burials.tsv), with an archive first-base damage estimate of 6.4% and mitochondrial consensus agreement of 97.3–98.9%. [Earlier checks](../07_erfurt_zeytinliada/REPRODUCTION.md) identify the four libraries in the alignment. These quality measures leave uncertainty about autosomal contamination in the particular fragments used here.

## Estimands

The primary data are independent of the marker list used for the original scores in the limited sense that every position on that list is excluded. They reuse individuals and libraries. Linkage and proximity to capture targets remain possible sources of dependence. The auxiliary `separate` analysis removes every read overlapping any of the 1,243,531 archive positions and retains only sites still observed in both women. This is a stricter separation by molecule. The `strict` analysis changes end trimming and mapping quality. Both retain the primary requirement of compatibility with the reference allele pair. The `global` analysis retains the European site selection and uses the full reference for frequencies and simulations.

The map and genetic positions come from the [original regional grid](../03_interval_validation/counts.py). Within chromosome 3, interpolate by physical position between its markers. Each span includes its left endpoint and excludes its right endpoint. The two proposed 12 cM windows overlap in the 8 cM primary region. The 4 cM halves partition that region. Other controls tile 0–216 cM on chromosome 3 in 8 cM steps, excluding any window that intersects 57–73 cM.

At each eligible 1000 Genomes Phase 3 position let the two women contribute read counts for the two alleles. A homozygote emits its allele with probability 0.99 and a heterozygote emits either allele with probability 0.5. Integrate each person's likelihood over her other chromosome using the panel allele frequency. Under sharing draw the remaining allele once for both women. Under background draw that allele independently for each woman. Sum natural log ratios of the two marginal likelihoods. A positive score favors one copy under this model. Linkage limits the independent information in the sum.

The [score table](outputs/scores.tsv) compares each observation with 4,096 simulated outcomes per condition. Draw one phased chromosome from each of four distinct reference participants. The first individual receives copies A and B. The second receives C and D under background and A and D under sharing. Use the observed count depths and the same error model. The draws preserve correlations along the reference chromosomes. The primary panel comprises 503 European participants. The alternative includes all 2,504 participants. Neither represents the two historical populations exactly.

The background rank counts simulations at least as high as the observed score. The shared-copy rank counts simulations at or below it. Sensitivity is the fraction of one-copy trials exceeding the background 95th percentile. It describes that single score at a fixed position. It supplies neither the sensitivity of the full decision rule nor the probability of kinship. The [other windows](outputs/controls.tsv) provide a per-site comparison for the same pair. A failed check at little or no coverage carries limited information.

## Running from the public files

Use a fresh copy on the compute host with the archived public tables retained separately. The pilot used Python 3.11.18, NumPy 2.4.6, pysam 0.24.1, cyvcf2 0.35.1, G++ 15.2, BWA 0.7.19, samtools 1.25 and AdapterRemoval 2.3.4. Set `PY` to the analysis interpreter, `ARIA2C` to the four-connection downloader, and put BWA and samtools on the path. Set `CACHE` to the public cache containing `shared_public/refs/hs37d5/hs37d5.fa` and its BWA indexes. Set `PRIOR` to the directory with the verified map and I14741 array counts, `WIDE` to the original regional directory with `panel.npz`, `BCF` to the chromosome 3 reference with adjacent CSI index and `POP` to the corresponding sample panel. The [manifest](outputs/inputs.tsv) pins file contents.

Run one transfer at a time. The downloader inherits the earlier four-connection HTTP settings, including five-second checkpoints. Keep each partial file and its aria2 control together. A restart calls the same transfer command. The code requires a successful exit, absence of the control file and exact byte count and MD5 before promoting a completed file. It records SHA-256 and checks the Erfurt input against its earlier digest. The raw QED-7 filename encodes the number sign as `%23`.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" -B archive.py
"$PY" -B evidence.py --metadata
"$PY" -B test_reads.py
# Extract the pinned Ubuntu package under work/local without changing the system.
(cd work && apt-get download adapterremoval=2.3.4-1build1 && \
  dpkg-deb --extract adapterremoval_2.3.4-1build1_amd64.deb local)
nice -n 15 "$PY" -B transfer.py ERR3210477
nice -n 15 bash pilot.sh merge
nice -n 15 bash pilot.sh pilot
nice -n 15 bash pilot.sh align
nice -n 15 "$PY" -B extract.py QED-7 "$PRIOR" "$WIDE"
nice -n 15 "$PY" -B transfer.py I14741
nice -n 15 "$PY" -B extract.py I14741 "$PRIOR" "$WIDE"
nice -n 15 "$PY" -B score.py "$PRIOR" "$BCF" "$POP" --out work/replay
nice -n 15 "$PY" -B projection.py "$PRIOR" "$BCF" "$POP" --out work/replay
nice -n 15 "$PY" -B filters.py "$PRIOR" "$BCF" "$POP" --out work/replay
for name in scores controls overlap projection filters influence
do
  cmp "work/replay/$name.tsv" "outputs/$name.tsv"
done
```

The pilot first timed 100,000 merged fragments. The full lane repeated those fragments once as part of the complete alignment. Only the complete alignment enters the count table. AdapterRemoval uses a fixed seed and one thread. BWA aligns the merged fragments as single reads against the whole human reference with decoys. Keep chromosome 3 only after mapping. Sort and mark duplicate fragments. The resulting single-end records have no read-pair library-size estimate.

The QED-7 transfer resumed after a stall at 99%. The Erfurt transfer retried an initial HTTP 403. After the downloaded Erfurt alignment passed its MD5 check, the transfer wrapper supplied the SHA-256 field twice when assembling its return record. The corrected wrapper keeps the previous checksum separate from the computed one. It reused the completed file, verified both digests and retrieved the index. The Erfurt timing includes both executions of the transfer routine and excludes the interval spent correcting the wrapper.

The counter verifies sample names, reference lengths, mapped totals and separate pysam recounts of three 250 kb regions starting at zero-based offsets of 40, 53 and 190 million bases. The first attempt stopped during counting. A signed 32-bit offset could overflow beyond position 178,956,970 in the twelve-cell array. The corrected counter uses a 64-bit offset. The third recount tests the region beyond that boundary. All reported counts use the corrected version. Erfurt counts must match both alleles in the earlier chromosome 3 array counts. Check the QED-7 sample outside 57–73 cM against all four available cemetery records on the original array, reporting both common sites and transversions. The stored chromosome 3 counts and sorted alignment permit a second analysis without retransferring this run. Joint analysis with further runs requires duplicate removal across the library.

Run-time and file-size records describe the original host. The original run recorded wall time and peak resident memory with GNU time. Its wrappers saved successful exit codes, stage logs and timings in the ignored work directory for `stages.py` and `readout.py --timing`. The former checks completed files before releasing temporary downloads. The latter assembles the compact measurements. Neither wrapper is required to replay the six numerical tables. The [projection protocol](PROJECTION.md) describes the depth assumptions and the difference between projected sensitivity and observations.
