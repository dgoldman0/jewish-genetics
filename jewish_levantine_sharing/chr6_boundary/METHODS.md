# Comparing original reads with the chromosome 6 reference

The [design](DESIGN.md) fixes the comparison after the discovery
of six discrepancies. The [phasing check](PHASE_CHECK.md) follows the
first inspection of archived modern copies. A [quality check](LIBRARY_CHECK.md)
changed which Tàrrega file supplies the primary result. All tests concern one
previously selected region. All coordinates are one-based and inclusive
on GRCh37. Left means lower coordinates.

## Which bases can be compared?

We repeated the [earlier marker alignment](../chr6_reconstruction/panel.py)
for the public Bray sample, including a million bases on either side of
100,289,626–106,369,045. We checked the calls on the discovery grid
against the earlier genotype matrix, then checked every position in
the original interval against the [published B0047 comparison](../chr6_carriers/outputs/modern_proxy.tsv).
The extended array has 1,565 markers, including 1,043 in the original
interval. We used only sites at which the array recorded the same allele
on both copies of B0047. These give an observed reference without
assigning either copy to a parent. The available sites can be an
unrepresentative sample of the underlying DNA.

We aligned the 1000 Genomes Project and Human Genome Diversity Project
(HGDP) panels using the [previous allele and coordinate rules](../chr6_dating/screen.py).
The first panel covers all 1,565 positions. HGDP covers 1,557, including
all six disputed sites. The original six sites and 54 linked markers
retain their [earlier definitions](../chr6_disagreements/README.md).
The two strings in the tables refer to six separated sites in order of
increasing coordinate. H denotes CTTAGA, the Tell Masaikh estimate,
and M denotes TGCGAG, observed on both copies of B0047. At linked
markers the labels denote the alleles that tracked each string in the
reference panel.

## Sequencing evidence

The [samples](outputs/samples.tsv) retain the dates, assays, damage
and contamination fields from the source review. The [run ledger](outputs/runs.tsv)
specifies the public projects, files, lengths and digests. We checked
each run against the archive size and MD5 and recorded SHA-256. For
Tell Masaikh and both Tàrrega libraries we also had previous file
SHA-256 values. Replicating an observation in these files checks the
handling of the original data. The reads helped inform the earlier
genotypes and are not an independent sample of people.

| Person | Public run | Preparation |
|---|---|---|
| R3359.SG, Tell Masaikh | ERR9856820 | Shotgun, normalized alignment from the Sequence Read Archive |
| ROQ4, Tàrrega | ERR16914979 | European Nucleotide Archive single-end reads, catalogued as whole genome |
| ROQ4, Tàrrega | ERR16914980 | European Nucleotide Archive single-end reads, targeted capture |
| I13865.AG, Erfurt | ERR9837046 | 1240k capture, normalized alignment from the Sequence Read Archive |

For Tàrrega we used BWA-MEM 0.7.19 with hs37d5, ten threads and a fixed
batch size of 100 million bases. We removed duplicates with SAMtools 1.25 in each
library separately. For existing alignments we excluded flagged
duplicates. We checked chromosome 1 and 6 lengths, retained primary
alignments passing quality control and required mapping and base
qualities of at least 30. At each unique biallelic reference site from
99,289,626 to 107,369,045 we counted each observed reference or alternate
base after removing seven bases at each end, then repeated with two.
The [read counter](../../historical_network/23_sidon_and_levant_trios/stage1b_offpanel_read_checks.py)
requires at least five bases beyond the trimmed ends and counts
overlapping mates once per site. We retained compact counts and source
records before removing the temporary alignments and downloaded reads.

The [two-file check](outputs/overlap.tsv) found that every reference
and alternate count in the Tàrrega capture run was matched or exceeded
in the larger run at both trims. Of the 32,755 sites covered by
capture with the stricter trim, 31,219 had exactly the same pair of
counts in both. This pattern makes independence implausible, even
though aggregate counts cannot establish which molecules are repeated.
We report ERR16914979 alone (labelled `wgs` by archive designation).
The planned sum (`combined`) remains available for sensitivity checks.
The two estimates of the main difference agree to 0.001 percentage
points. The count of European chromosomes matching or exceeding that
difference changes from 78 with the sum to 77 with the larger run alone.

The [identity checks](outputs/identity.tsv) compare unanimous reads
against the same person's imputed homozygotes at genotype probability
at least 0.999, their original single-allele observations, and the
intersection requiring agreement between the two. The strongest check
uses that intersection and at least three reads. We tabulate all sites
and transversions separately. Different reads of a heterozygote can
disagree with a single-allele observation. A small denominator limits
interpretation even at perfect agreement. The [earlier count replay](outputs/recount.tsv)
covers the common reference and alternate bases over the previous
Tell Masaikh grid.

## What the contrast measures

At each covered site we calculate the fraction of usable bases different
from B0047. We average those fractions over sites, so extra depth at one
site cannot give it extra weight. At exactly the same sites we also
calculate the fraction of reference chromosomes that differ from B0047.
Subtracting observed mismatch from that expectation gives excess
agreement in percentage points. A positive result means more agreement
with B0047 than a random chromosome from this panel would have at those
sites. Both historical chromosomes can contribute to the observed
fraction. For the sensitivity comparison we add the two ROQ4 files'
counts at each site before averaging across sites.

The main [windows](outputs/windows.tsv) are 99,403,515–100,403,514
and 100,403,515–101,403,514. The clean comparison masks every site
among the six and the 54 tags that intersects the array. We used the
1,006 European chromosomes in 1000 Genomes and repeated with all 5,008.
We report each person's right minus left [change](outputs/contrasts.tsv)
and the Tell Masaikh change minus the Tàrrega change in the
[comparison table](outputs/difference.tsv). Select `tarrega_library=wgs`
for the primary file. A positive change at Tell
Masaikh and a positive difference are the predicted signs. The count
rule requires at least 20 sites on each side, including five
transversions. The tables apply the same flag to restricted subsets,
so a transversion-only row needs 20 transversions on each side for
its own flag. Identical-site comparisons restrict both people to the
sites covered in both. Checks also restore selected sites, omit the
entire prefix from 100,289,626, retain only markers outside the original
grid or omit one 250,000-base window at a time. The latter use the primary
trim, European background and individual coverage.

The reference comparison substitutes each phased 1000 Genomes chromosome
for B0047 on the same marker mask and recomputes the entire contrast.
The background frequencies stay fixed and include that chromosome.
The column `at_least` counts reference contrasts at least as positive as
the B0047 result. Chromosomes are paired within people, sites are linked
and B0047 was chosen for its fit to the region. These counts describe
the comparisons and do not estimate a probability of shared descent.
The [marker table](outputs/measured.tsv) retains the inputs needed to
check the B0047 statistics separately from that distribution.

## Modern and historical searches

For each [modern comparison](outputs/recurrence.tsv) we require at least
95% of the homozygous B0047 sites in the specified length starting at
100,403,515. The full length ends at 106,369,045. A person passes if
there is no opposing homozygote among called sites. Either copy can
supply the reference allele. A phased chromosome passes if it has no
different allele. The unrestricted column includes people with
incomplete six-site data. Assigning either string requires all six
sites. The double fit requires heterozygosity at every one. The
European subset belongs to 1000 Genomes and cannot be added to it.

For every compatible first quarter of a million bases we recorded the
last incompatible site on the left, the first subsequent typed
compatible site, and the next incompatible site on the right. Counting
the [same two bounds](outputs/repeated.tsv) tests how often the marker
pattern recurs in a panel. Ascertainment, linkage and phase switching
can produce a repeated pair of marker positions. The Tell Masaikh
reads do not observe the last disputed site directly.

We recovered the archived Beagle 5.5 outputs with and without B0047,
verified their sample order, input calls, alleles and stored target
copies, and examined the [two estimated copies](outputs/phase.tsv) for
each available candidate. For each of seven people we then reran Beagle
separately on the full 1,565-marker grid using 453 background participants
and three seeds. We removed all 14 people compatible over the first two
million bases from the background and restored only the target, with
no simulated profiles. We kept the earlier map and disabled imputation.
We chose the closer copy solely by the later differences on called
markers, counted ties, then read its six-site assignment. The six sites
were available to Beagle itself. These are tests of sensitivity to the
composition of the panel. The [earlier calibration limits](../chr6_carriers/README.md)
still apply.

For the historical comparison we reused the 41-panel collection and
two frequency groups of the [carrier search](../chr6_carriers/METHODS.md).
The same experimental toolkit program `scan_consensus.py` received two
observed pairs, B0047 with B0418 and B0047 with B0462. Each observed
genotype had probability one on its recorded value. Missing sites and
sites without a fixed B0047 allele supplied no evidence. The search used
only the later interval. We retained the program's split, transversion
and continuity criteria. We reviewed the earlier sites after selection
and retained both existing historical references in the collection
regardless of score. The [source review](outputs/quality.tsv) gives
the published dates, assay, family and quality fields from the Allen
Ancient DNA Resource v66.p1 for the reviewed people. Repeated screens
reuse targets and much of the same template.

## Reproduction and checks

The [input ledger](outputs/inputs.tsv) identifies public sources, hashes
and the toolkit revision. The compute host needs the parent study,
the previous reconstruction, disagreement, dating and carrier caches,
the 1000 Genomes and HGDP panels, hs37d5 and the existing study
environment. The archived carrier input ledger should match the
repository. If the compute checkout predates completion of that ledger,
stage the committed copy as `work/carrier_inputs.tsv`. The script checks
its hash against the previous study's manifest.

From this directory on the compute host, use the following commands.
The read preparation reuses verified compact archives when present.
All other large intermediates remain under the ignored work directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python_bin=../../.venv_study3/bin/python
nice -n 15 "$python_bin" -B archive.py wgs syria erfurt capture
nice -n 15 "$python_bin" -B region.py
nice -n 15 "$python_bin" -B historical.py
nice -n 15 "$python_bin" -B modern.py
nice -n 15 "$python_bin" -B refit.py
nice -n 15 "$python_bin" -B observed.py
```

Retrieve the compact output tables. On the local checkout run
`python3 -B finish.py "$public_anno"` with the path to
`v66.p1_1240K.aadr.PUB.anno` in the variable `public_anno`. Run
`python3 -B figure.py` and `python3 -B verify.py`. The verifier uses
the standard library. It checks source links, archived table hashes,
the modern and historical comparisons, diagnostic counts and the
B0047 window arithmetic. With NumPy and the compute host's prepared
reference data, the additional call `python3 -B verify.py work/aligned.npz`
recomputes the main reference ranks by counting mismatches directly.
For a separate check on the compute host without the local source
review files, run the following command after `observed.py`.

```sh
nice -n 15 "$python_bin" -B -c 'from verify import get, check_ranks; check_ranks(get("measured"), "work/aligned.npz")'
```

The independent count reproduced all 48 effects and control counts
across trim settings, marker types, population references, individual
and shared site sets, both people and their difference. The local
verification recomputed 1,600 window summaries, 304 changes and 160
between-person differences including sensitivity checks. Repeating the
original alignments or phasing requires the corresponding public data.
