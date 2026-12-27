# How to reproduce the Tell el-Hesi comparison

## People, dates and observations

The [sample table](outputs/samples.tsv) joins the [historical register](../../eastern_mediterranean/02_historical_search/outputs/people.tsv)
to the [original screening quality measures](../22_levant_medieval_jewish_geva/outputs/stage1_sample_qc.tsv).
It includes published date ranges, assays, reference build, library damage, contamination
fields, quality warnings and series or run identifiers. A dot or missing estimate means
that the register lacks that measurement. The register and the run actually used have
separate accession fields. For example, the chromosome reads for Tell Masaikh R3361
come from PRJEB53564, run ERR9856986. The catalogue cites other series for the
publication. Three Erfurt capture profiles (I14738, I14740 and I14847) use shotgun
rows for raw comparisons with the same people. The exposure of the three Norwich
profiles to base-composition bias in the original register is why we use the
[reconstructed profiles](../17_sb604_19panel_screen/README.md). They remain
sensitivity comparisons.

The [excavation report](https://doi.org/10.1086/720748) dates the Tell el-Hesi
cemetery to 1600–1800 CE. The [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW)
(v66.p1) assigns 1400–1700 CE by archaeological context. Neither dates a journey.
I11095 and I11094 are sisters, interpreted as fraternal twins. The two Erfurt
burials belong to the cemetery that closed in March 1349. Their published ranges
extend beyond that date. The cemetery supplies a historical upper bound on burial,
without fixing either death to the massacre. ROQ4 comes from the July 1348 mass
grave in Tàrrega. The earlier Syrian and Lebanese people span 431–827 CE. R3361
from Tell Masaikh has a calibrated range of 1176–1264 CE and SI-45 from Sidon
has a range of 1222–1280 CE.

[The earlier Tell el-Hesi study](../../eastern_mediterranean/01_ottoman_palestine/README.md)
describes the family and burial context. This comparison concerns the transmission
of DNA. The burial record provides no basis here for identifying an immigrant or
attributing a religious identity to the sisters.

## What the small tables measure

- [Recurrence](outputs/recurrence.tsv) counts the original calls of at least four
  centimorgans (cM) passing Study 22's euchromatic filter in each of the 27
  higher-coverage medieval people. At least 70% of autosomal calls had a genotype
  probability of 0.99 or higher. Each person contributes once to the denominator
  at each density, including zero hits. Different chromosomes break physical
  linkage. Shared ancestry and ascertainment can still correlate counts.
- [Grid](outputs/grid.tsv) records each inclusive GRCh37 interval. Left and right
  refer to increasing physical coordinate, with each flank extending 2 cM on the
  original map. The shorter chromosome 2 interval fits inside the longer one.
  Even its flanks overlap parts of the longer target. Each flank is disjoint from
  its own target. The positions, alleles and maps must agree across the medieval,
  Levantine and Sidon imputation files. Only exact allele pairs or explicit
  reversals enter raw comparisons.
- [Copy comparisons](outputs/copy_checks.tsv) use the existing Genetic Kinship
  `copies.compare` likelihood for one observed allele per person. Repeated letters
  in an assignment denote a common ancestral copy. In a three-person comparison
  `AB/AC/AD` gives everyone A, whereas `AB/AC/BD` connects the first person to
  each other person through a different copy. The difference is the natural log
  likelihood of the common-copy assignment minus that of the best alternative.
  Each marker must have at least two observations of each allele in a reference
  panel of at least 14 chromosomes. Missing calls drop out of that comparison.
  The columns beginning with `drop` omit one quarter by genetic length, counting
  from the lower coordinate. The largest internal marker gap is given in cM.
- [Panel markers](outputs/panel_tags.tsv) count jointly observed 1–5% worldwide
  minor alleles, with separate counts for transversions, the substitutions less
  sensitive to the main forms of ancient DNA damage. The other marker class
  consists of transitions. A callable rare site is an opportunity even if nobody
  carried the minor allele. The separate mismatch counts use imputed calls with
  maximum genotype probability at least 0.99 in every person. Copy choices run
  from 00 to 11 for pairs and 000 to 111 for triples, in sample order. We count
  sites where the selected copies disagree, and mark a minimum shared by multiple
  choices as a tie. Compatibility also requires the observed rare allele on every
  winning copy at that site. Statistical phasing can switch which chromosome a
  copy label represents. No raw observation here establishes phase by itself.
- [Extensions](outputs/extensions.tsv) reports the registered test in both
  directions along the chromosome. Each of nine pair tests has 33 possible third
  people. The 297 comparisons include overlapping windows, relatives and
  permutations of the same people. Each row reports one flank. A positive raw
  margin must survive in both marker classes against both reference groups, with
  at least 20 jointly observed transversions per group and positive transversion
  margins in all four omissions. Both intervals must have the same unique best
  imputed copy choice and at least one jointly observed compatible rare
  transversion in each. The full chromosome 4 controls must also separate for
  three-person interpretation. [The boundary check](outputs/control_bounds.tsv)
  is a diagnostic added after inspecting those controls.
- [Identity](outputs/identity.tsv) compares unanimous reads at depth three or
  higher outside the target intervals against a raw public allele. Apply the
  100-site and 99% minima within each sampled region for the primary trim.
  [Depth sensitivity](outputs/depth.tsv) shows progressively stricter minimum
  depth and ranks the expected person against other roster members with at
  least 100 sites. Coverage can vary across comparisons. Insufficient sites
  leave the regional check open.
- [Read tests](outputs/read_tests.tsv) reuse Study 23's likelihood for one
  shared copy against none. Use only positions outside the union of the public
  2M, 1240k and imputation grids and retain sites reaching 1% minor allele
  frequency in either 1000 Genomes group. These are fresh positions from the
  same individuals and often the same libraries. Neighbouring alleles remain
  linked. [The replay](outputs/mask_replay.tsv) repeats the old and new masks
  on identical chromosome 1 counts. [Sequence tags](outputs/sequence_tags.tsv)
  count at least one minor read in both people and separately require absence
  of any major read for the last column.
- In the read tables, `eur` uses 503 European people and `all` uses all 2,504
  people in 1000 Genomes Phase 3. These overlapping panels supply allele
  frequencies. They cannot locate a medieval ancestor. With the observed
  depths, error probability 0.002 and seed 2301, the Study 23 routine simulates
  4,096 draws under each model. The background tail (`p_bg`) is the fraction
  matching or exceeding the observed log likelihood ratio under no sharing.
  Sensitivity is the fraction exceeding the background 95th percentile under one
  shared copy. The opposite tail (`p_ibd1_le`) is the fraction at or below the
  observed score under one shared copy. Both models can fit poorly. A zero tail
  means no qualifying simulations. Neither model accounts for linkage, the prior
  genome-wide search or local population history.
- [Controls](outputs/read_controls.tsv) give raw scores and average mismatch
  probability for a randomly chosen read per person at jointly covered sites.
  The 12 equal-width windows begin 2 million bases beyond the target towards the
  chromosome interior. The rank counts control scores at least as high as
  the target, plus one. Only controls with shared observations count. Site and
  allele frequencies vary across windows. The registered mismatch test compares
  the target to the median control mismatch, separately from the score rank.
  [Additional read checks](outputs/read_boundaries.tsv) cover each flank and the
  exact intersection of the Erfurt calls with Tell Masaikh and Tell el-Hesi.
  These were specified in [the diagnostic note](DIAGNOSTICS.md).
- [Pair decisions](outputs/pair_summary.tsv) apply the [registered rule](DESIGN.md).
  Both background tails must be below 0.05 with positive scores, both
  transversion scores nonnegative, mismatch below the control median, a
  positive European score with seven bases trimmed, and adequate identity
  checks. We show the primary screen with the standard regional identity check.
  The design specifies withholding positive conclusions for a flagged person
  without specifying how to combine regions or trims. We also apply that
  instruction conservatively across every region and both trims for each
  person. The final `read_support` field requires both the primary screen and
  this stricter interpretation. A positive read test concerns local similarity. The panel extension,
  evidence for three people and migration direction are separate questions.
- [Shared sites](outputs/shared_sites.tsv) identifies the positions behind the
  aggregate rare observations. [The two-site diagnostic](TAG_CHECK.md) reports
  [modern co-occurrence](outputs/modern_tags.tsv) and [scores after exclusion](outputs/site_sensitivity.tsv).
  Its likelihood comparison reuses the deterministic score without using the
  simulation tails. The earlier tables and the decision rules stay fixed.

## Computation and replay

The scripts use public data only. [Inputs](outputs/inputs.tsv) records the
public accessions, byte counts, SHA-256 hashes, source metadata, analysis
programs and executable identities. The first normalized copy of ERR16136697
passed its transfer digest but the header probes failed to identify chromosome 1.
The [exclusion record](outputs/excluded_input.tsv) links it to the
checksum-verified original alignment. We used original submitted alignments for
both Erfurt individuals, the normalized public alignments for Tell el-Hesi and
Tell Masaikh, and only the single-end whole-genome library of ROQ4. BWA-MEM
aligned that last library to hs37d5 and SAMtools removed duplicates.
Primary reads must pass vendor filters and have mapping quality at least 30.
Count only reference and alternate bases of quality at least 20, once per
overlapping read pair. Trim two bases from each end, seven for ROQ4, then
repeat with seven for all. The hashes identify the archived regional counts
and accompanying metadata. Temporary raw downloads were released after
verification. The five retained count archives total 12,398,025 bytes from
1,884,591,765 bytes of source files. They hold selected regions and filters
only. A second run from the archived counts and existing reference panels
reproduced all 14 raw comparison, control and diagnostic tables byte for byte.

On a checkout with the public companion study and source manifests, run
`python3 -B roster.py` to rebuild the roster and recurrence table. On the
analysis host use the same study directory, the two preceding studies, the
companion Genetic Kinship toolkit at revision
`637fe9c43d445e5738341b8da06d1203e5c67252`, the checked sample table,
the existing public reference caches and the study Python environment. The
following steps reuse verified counts when available. Rebuilding them from
scratch requires the five public runs. The rejected transfer is unnecessary.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python_bin=../../.venv_study3/bin/python
nice -n 15 "$python_bin" -Bu prepare.py ROQ4 I11095.AG I14741.AG.TW:bam I13863.AG.TW:bam R3361.SG
nice -n 15 "$python_bin" -Bu compare_copies.py
nice -n 15 "$python_bin" -Bu analyze_reads.py
nice -n 15 "$python_bin" -Bu replay.py
nice -n 15 "$python_bin" -Bu diagnostics.py
nice -n 15 "$python_bin" -Bu tag_audit.py
nice -n 15 "$python_bin" -Bu tag_check.py
nice -n 15 "$python_bin" -Bu provenance.py remote
```

After retrieving the small tables, run `python3 -B provenance.py local`,
`python3 -B summarize.py`, `python3 -B figure.py` and `python3 -B verify.py`.
The figure requires Matplotlib. The verification script uses the standard
library with Python 3.11 or later. It recomputes decisions and checks the
saved counts, orientations, control boundaries and input identities available
in the checkout. Reproducing the likelihoods themselves requires the analysis
host's public reference panels and count archives.
