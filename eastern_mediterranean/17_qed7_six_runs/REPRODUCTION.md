# Reproducing the six-run chromosome 3 comparison

The [study design](DESIGN.md) was recorded in `d7dca28` before scoring. The [first read study](../16_qed7_reads/REPRODUCTION.md), archived in `56db6c8`, supplies the reference panel, map, likelihood, controls, public sample records and the Erfurt read counts. The [input register](outputs/inputs.tsv) pins those sources and the five additional runs from [European Nucleotide Archive sample ERS3189338](https://www.ebi.ac.uk/ena/browser/api/xml/ERS3189338).

## Verification from the tables

Run `python3 -B verify.py` from this directory with Python 3.11 or later. The compact audit uses the Python standard library and the public tables from the two studies. It checks the five accessions, expected sizes, published digests, sample identifiers, read totals, joint duplicate removal, sample comparisons, diagnostic positions, simulation counts and all decisions. It recalculates the summary and the contributions of the two halves. Recomputing the scores requires the read counts and phased reference.

## Files and checks

QED-7 is the Roman-period woman from Qornet ed-Deir published by [Haber and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/). The six small sequencing runs all belong to library NT1254809F. The pilot supplies the sorted alignment of ERR3210477 **before** duplicate removal, its filtered counts for identifying new positions and the counts from the [Erfurt](https://doi.org/10.1016/j.cell.2022.11.002) capture alignment ERR16136697 for I14741. Do not pool alignments already purged of duplicates. The original [sample and assay checks](../16_qed7_reads/REPRODUCTION.md) apply, including the absence of an independently estimated autosomal contamination rate for either subset of reads.

Use a fresh working copy. Keep the archived tables available separately for comparison. Set the same analysis interpreter, executable search path, public references and map directories as in the pilot. Retain the pilot's AdapterRemoval binary, pre-duplicate chromosome 3 alignment, two count files and the five small indexes from the pilot's archive inventory. Copy the five relevant `.cram.crai` indexes from its work directory to this study's work directory. A workstation restart can resume the batch command. Each completed lane needs its stored alignment, matching SHA-256 and matching read count. Each ongoing transfer needs its data and control file together.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
for run in ERR3210471 ERR3210483 ERR3210489 ERR3210495 ERR3210501
do
    cp "../16_qed7_reads/work/$run.cram.crai" work/
done
nice -n 15 bash batch.sh
nice -n 15 bash finish.sh "$PRIOR" "$WIDE" "$BCF" "$POP"
```

The [transfer routine](fetch.py) uses the pilot's four-connection aria2 client. Run one transfer at a time. It requires successful completion, absence of the control file, the expected byte count and published MD5. Record SHA-256 before admitting any file. The failed download and transfer times in the archived tables describe the original host and transfer history. A clean repeat can produce the same numerical results without encountering the original transfer errors.

### Recovering a damaged transfer

The first download of ERR3210471 returned success and the correct length. Its MD5 differed from the [public run record](https://www.ebi.ac.uk/ena/browser/api/xml/ERR3210471). A header and record count check gave the expected number of reads. Full decoding encountered a block checksum failure. The [container check](blocks.py) split the file at boundaries from the verified public index and decoded groups of containers, subdividing failing groups to locate the error. Container 1078, counted from zero, occupied bytes 342,123,873 through 342,425,561 inclusive.

A separate retry slowed after about 123 MiB. The incomplete file and its aria2 control were kept together. For the original closed transfer, the [recovery procedure](repair.py) requested the single 301,689-byte container separately, required HTTP 206 and checked the exact range and length. It inserted the response into a separate copy. This changed 199 bytes. The complete reconstructed file matched the published MD5, passed a full decode and received a new SHA-256. The regular transfer routine checked the full file again before alignment. Only that verified copy entered the analysis. Never append data to a partial download or overwrite an active control file.

### Alignment and scoring

The five small files fit one at a time, so each was processed in one pass. The pilot resource estimate used smaller chunks. The [mapping script](map.sh) uses the pilot's merger, reference and BWA settings, keeps chromosome 3 after whole-reference alignment and sorts each run. The [combination step](combine.py) merges all six sorted files, checks the total mapped records, removes duplicates across read groups with samtools, verifies each retained group and repeats the pilot's count checks. All five additional runs and the original run share a library. Multiple observations are possible at a site, even after duplicate removal.

The [analysis](evaluate.py) repeats the pilot's simulations at the new observed depths. It also removes every physical position with a passing QED-7 observation from the pilot before scoring the additional positions on their own. Both analyses retain the full archive-panel exclusion. A separate calibration draws 4,096 background and one-copy trials for each comparison window using its own phased reference sites, allele frequencies and depths. A lower background fraction means fewer simulated background comparisons achieved that score. These fractions help compare windows of different densities. They do not adjust for the searches that led to this pair.

The observation at every previously influential position is traced to its remaining read group, distance to the nearest fragment end and mapping quality. Joint duplicate removal can select a different representative of the same molecule. Coverage can change even at a previously measured position. The main and additional scores therefore need not sum with the pilot scores.

The finishing script replays ten numerical tables and requires byte identity. The capture alignment, mapping, extraction, identity and duplicate checks precede this replay. Run `python3 -B record.py` in a full public checkout to regenerate provenance, timing summaries and the pilot comparison for this recorded run. The [transfer and processing measurements](outputs/performance.tsv) include the failed full download and the second transfer through suspension and closure. The recovery time includes full decoding. Work on the first damaged file and the interrupted transfer partly overlapped. Per-stage times and total elapsed time answer different questions.

The first transfer started at 17:40:11 UTC on 20 December 2026. The wall clock at the end of the replay read 19:28:19 UTC. The largest set of active files occupied 2,539,266,815 bytes. Allow another 605,953,415 bytes for the failed copy, 250,096 allocated 512-byte blocks for the partial retry and about 33 MB for previously sorted alignments. The processing peak of 7,311,468 KiB occurred during the joint count. The remaining-run estimates scale the 3,028.67 seconds of transfer calls by archive bytes and the 3,302.89 seconds of merge and alignment by read ends. They assume comparable performance on much larger input and are planning estimates only.
