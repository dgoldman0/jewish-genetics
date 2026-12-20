# Reproducing the Erfurt comparisons

## Compact audit

From this directory, run `python3 -B verify.py` with Python 3.11 or later. It uses the standard library and the public tables in this repository. The audit checks the identities of the local inputs, eligibility of every pair, repeated controls, interval intersections, screening totals, read metadata, additivity of site counts, simulated recovery summaries, partner exchange and replay digests. It reproduces the seven [summary tables](summarize.py) in temporary storage.

For the optional source audit set `KINSHIP_REPO` to a checkout of [Ancient DNA Cross-Site Kinship](https://github.com/dgoldman0/adna-cross-site-kinship) containing both method revisions in the [manifest](outputs/inputs.tsv). The source repository here must contain the design revisions as well. Set the last three arguments to the files listed below, retaining the spreadsheet filenames.

```sh
python3 -B verify.py --method "$KINSHIP_REPO" --literature "$ERFURT" "$BALKANS" "$SOUTHERN_ARC"
```

* `ERFURT` is [Waldman et al., Data S2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867422013782-mmc2.xlsx), saved as `waldman2022_mmc2.xlsx`. Table 1 identifies the graves, including three people without individual radiocarbon dates.
* `BALKANS` is [Olalde et al., Data S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10752003.1/NIHMS1944038-supplement-Data_S2.xlsx), saved as `NIHMS1944038-supplement-Data_S2.xlsx`. Table 1 gives the two Croatian contexts.
* `SOUTHERN_ARC` is the [authors' ZIP archive for Lazaridis et al.](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip). The audit reads the individuals, libraries and radiocarbon tables inside the nested supplementary ZIP. Data S3 rows 231 and 233 bind the radiocarbon measurements to the two Çapalıbağ individuals.

The optional audit reads the original Git objects, checks the software hashes, regenerates the manifest and checks source dates. Reproducing the numerical observations requires the public panel and the specified portions of the alignments.

## Order of the tests

The [first design](DESIGN.md) specified the western comparisons and the two Croatian intervals. The [sensitivity comparison](SENSITIVITY.md) followed the first read results. The [individual-stretch search](SHORT.md) followed the absence of qualifying regional matches. The [Çapalıbağ comparison](ANATOLIA.md) followed the individual-stretch search. The [resolution check](RESOLUTION.md) and [partner exchange](PAIRING.md) address observations from those results. Each design is versioned separately. The steps reuse people, markers and libraries.

## Workstation calculation

Prepare a working copy with the deposited outputs preserved separately. The following commands export the pinned methods and tables, and obtain the European Nucleotide Archive (ENA) metadata. A saved [archive register](outputs/archive.tsv) also permits a rerun without refreshing the metadata.

```sh
python3 -B alignments.py metadata
python3 -B prepare.py --method "$KINSHIP_REPO"
```

Copy the Python files, `bases.cpp`, `work/stage` and `outputs/archive.tsv` into an isolated directory on the compute host. Set `HISTORICAL` to the working directory of the [prior study](../02_historical_search/REPRODUCTION.md) containing `work/wide/panel.tsv`, `work/wide/panel.npz` and `work/pilot.snp`. Set `FULL_SNP` to the full `v66.p1_2M_compatibility.aadr.patch.PUB.snp` file. All four hashes must agree. The analysis used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1, pysam 0.24.1 and GCC/G++ 15.2.0 on Linux. Run in a shell with Python from that environment.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TMPDIR="$PWD/work"
nice -n 15 python3 -B direct.py "$HISTORICAL" --workers 6
nice -n 15 python3 -B short.py "$HISTORICAL" --workers 6
nice -n 15 python3 -B reads.py
nice -n 15 python3 -B compare.py "$HISTORICAL" "$FULL_SNP"
nice -n 15 python3 -B diagnostics.py "$HISTORICAL" "$FULL_SNP"
nice -n 15 python3 -B compare.py "$HISTORICAL" "$FULL_SNP" anatolia
nice -n 15 python3 -B diagnostics.py "$HISTORICAL" "$FULL_SNP" anatolia
nice -n 15 python3 -B pairing.py "$HISTORICAL" "$FULL_SNP"
```

The individual-stretch pilot used every fortieth pair. The full regional search took 130 seconds and the individual-stretch search 25 seconds including reverse-order repeats. The two ENA transfers took 156 and 129 seconds, including indexes and alignment headers. Downloads totaled 414,920,191 bytes. The working set on disk occupied 6.3 GiB after the analysis. These measurements are specific to this workstation and connection.

### Pair records

The [regional results](outputs/direct/pairs.tsv) use the regional model at revision `ffcf18b`. The two dispositions `asymmetric` and `genome` denote a failed allele-direction check and insufficient segment support respectively. A value of `NA` for marker-selection votes means no baseline interval qualified. All five controls passed in all 20 priority selections. The [trials](outputs/direct/draws.tsv) and [reverse-order hashes](outputs/direct/replay.tsv) preserve the outcomes.

The [individual stretches](outputs/short.tsv) use the likelihood model at `a17edcf`. The full chromosome panel includes 1,145,078 autosomal markers. For this search the regional exclusions remove 25–35 Mb on chromosome 6 and 7–13 Mb on chromosome 8. The [reference lists](outputs/short_references.tsv) take one representative per family from the [merged family groups](outputs/families.tsv). Each pair excludes its own groups. If both people belong to the West the alternative reference uses the Balkans. The [additional results](outputs/short_checks.tsv) contain both sensitivity tests on each selected pair. A common length is the longest contiguous intersection. The [interval list](outputs/intervals.tsv) retains all primary stretches including zero intersections. Counts in [coverage](outputs/coverage.tsv) refer to distinct pairs even when a pair supplied more than one stretch. No two tests of the same pair are independent.

### Sequencing evidence

Each alignment index passes its ENA MD5 checksum. Its reference metadata supply the first and last compressed block offsets and the mapped record count. The range requests require HTTP 206, matching byte positions and total file size. A temporary sparse file places the verified bytes at their original offsets. The reader uses only the indexed chromosome, checks GRCh37, read groups, sample and library, coordinate order and mapped count, and compares all four base counts against a separate Python reader over two 250 kb regions per sample. The range tables record the SHA-256 hashes of the retrieved bytes. These checks do not cover the remainder of each alignment.

The counter discards unmapped, secondary, supplementary, duplicate and quality-failed reads. It requires mapping and base qualities from 30 to 254, removes five bases from each end and checks for single-end records. For concordance with archived calls the first four samples use unanimous reads at depth six or more, the four later samples at depth three or more. The genotype conflict test always uses depth six or more and likelihood odds of at least 20. Opposite homozygotes can occur by chance when a heterozygote contributes reads from only one copy.

The model compares the likelihood of one inherited copy with a population background. It integrates allele frequencies using a beta distribution with a half-count added to each allele, assumes a 1% read error, clips individual log likelihood ratios at ±3, charges 10 to start a tract and 0.05 per cM, and breaks a tract at empty half-centimorgan bins. The [Croatian references](outputs/references.tsv) comprise 43 people after excluding the two focal samples. The mixed comparison uses the 22 best-covered representatives from those families and 22 from Erfurt, excluding the focal families. The Anatolian read comparison reproduces the exact single-allele endpoints before interpreting either reconstruction. The markers in the interval likelihood analysis can differ between single calls and full reads because availability and thinning change.

For the [marker comparison](outputs/markers.tsv), match depth bins of 1, 2, 3–5, 6–9, 10–14 and 15 or more reads in each person, the class of change and membership in the original grid. Additional unique biallelic sites from the full map have a separate category. For the [off-panel analysis](outputs/outside.tsv), remove every position in the full map on the chromosome. Interpolate genetic positions from the earlier GRCh37 search map. Intervals include the lower limit and exclude the upper limit. Invariant sites count. For the between-person comparison, average over one read drawn from each person. For the corresponding within-person statistic sample two distinct reads from one person at precisely the positions retained for that contrast. The [four-person comparison](outputs/pairing.tsv) requires coverage in all four people. The columns sum expected differences, so fractions are possible. Shared reads across nearby bases preclude treating these counts as independent trials.

The [recovery calculations](outputs/recovery.tsv) insert zero or one common copy into the specified interval using the observed read depths. The flanks remain as observed. The fraction overlapping at least half measures total covered length within the nominated stretch. The likelihood summary uses the selected sites inside the interval, before the tract penalty. Each run compares with simulations of the same marker class. The observed intervals were selected from a much wider search. These simulations do not reproduce that selection.

### Return and check

Repeat the two comparison and two diagnostics commands from the count files and compare their 14 output digests with [the first run](outputs/read_replay.tsv). The direct, individual-stretch and partner-exchange commands store their own reverse-order results. Copy only the resulting tables back. In this directory run the following commands to recreate summaries and check the release.

```sh
python3 -B summarize.py
python3 -B prepare.py --method "$KINSHIP_REPO"
python3 -B verify.py --method "$KINSHIP_REPO" --literature "$ERFURT" "$BALKANS" "$SOUTHERN_ARC"
```
