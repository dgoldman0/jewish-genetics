# Evidence and reproduction

The [design](DESIGN.md) fixes the two questions, thresholds and controls.
The later sections identify checks selected after the first results.
The [input register](outputs/inputs.tsv) gives public sources, byte counts
and SHA-256 digests. The [historical register](outputs/samples.tsv) includes
accessions, assay type, published dates, build, damage and contamination
estimates, warnings and mappings between imputed and raw identifiers.
Missing assessments remain unknown.

## Data and identification

* All calls are on GRCh37 autosomes. The historical map contains 1,145,078
  markers from the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW).
  The [earlier trio study](../historical_network/23_sidon_and_levant_trios/README.md)
  supplies the raw-call loader and alignment of the ten eastern burials.
  We use damage-masked Norwich calls from PRJEB55223 where the original
  archive has a base-composition exclusion. The three Erfurt pairs of
  alternate capture and shotgun identifiers count once each. The
  historical comparison uses the shotgun observations for those people.
  We omit the second I14852 assay and the untyped network root ROQ12.
* The [primary and comparison groups](outputs/strata.tsv) comprise 27 medieval
  Jewish people, six Levantine people, four additional medieval Jewish
  people, I11094 (sister of I11095), two people from Soqotra, one from
  Nubia and one from Sidon. The Sidon raw data here are the released
  SI-45 calls. The imputed check uses the single-lane reconstruction in
  [the Sidon study](../historical_network/23_sidon_and_levant_trios/README.md).
  That lane's raw transversion agreement was 93.13% against a 99% target.
  A check of selected high-confidence homozygotes measures a different
  quantity. We keep all Sidon results in the sensitivity analysis.
* The [modern register](outputs/modern.tsv) uses study codes. AA denotes
  the Behar et al. 2013 public array, BB the Bray et al. 2010
  [GSE23636 array](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636)
  and DG the dense HGDP, SGDP and CEU comparison panel. These labels
  preserve the sampling groups of the source studies. The first 305 AA
  codes follow the [Ottoman Palestine pilot](../eastern_mediterranean/01_ottoman_palestine/README.md).
  They differ from the Behar codes of the blind modern study. The BB codes
  follow the existing 467-person public subset. Two previously identified
  duplicate Bedouin records were excluded from DG.
* We matched the Behar sites by physical position, the Bray sites by
  reference variant identifier and the dense genotypes by position
  and reference and alternate allele. Unresolved strand and repeated
  chip identifiers were excluded. Dosages count copies of the first
  historical allele. We compared every previously aligned Behar and
  Bray call, including missing values. The [Behar check](outputs/array_alignment.tsv)
  and [Bray check](outputs/bray_alignment.tsv) reproduced the earlier
  grids exactly. The [dense alignment](outputs/dense_alignment.tsv)
  reports the marker intersections. Across platforms we flagged pairs
  with at least 2,001 jointly typed markers and at most 2% disagreement.
  The [128 flags](outputs/duplicates.tsv) are one-to-one. We collapse
  them only for the supplementary distinct counts. Some mismatches can
  reflect assay differences.

## Fixed historical intervals

The [interval register](outputs/intervals.tsv) keeps 17 historical pair
templates at eight regions, eight prior containments and four control
tests. We used every clean historical segment in the [231-row subset of
the survey](../historical_network/22_levant_medieval_jewish_geva/outputs/stage1_levant_mj35_segments.tsv)
and all [826 earlier modern matches](../medieval_tsarfat/02_diaspora_ibd_and_european_source/outputs/diaspora_ibd_top_tracts.tsv)
to identify containments. A shared physical and genetic interval must
involve the same medieval person. The region around Tell el-Hesi on
chromosome 2 spans 4.353 cM. Its two templates use I13863 and ROQ4
separately. The Soqotra comparison and the other short intersections
retain their actual boundaries, including lengths below 4 cM.

At jointly called imputed loci we require maximum genotype probability
of at least 0.99 in each historical person. We checked the orientation
against unimputed observations at [homozygous sites](outputs/polarity.tsv).
The toolkit's `build_consensus_template` counts opposing homozygotes,
ignores two heterozygotes and fixes an allele where at least one person
is homozygous without opposition. At common sites `eval_template_scores`
compares the observed fraction of matching alleles with its expected
frequency, using 2,405 people from 1000 Genomes after excluding CEU.
Heterozygotes contribute one half. Both alternating sets of 250 kilobase
blocks must pass the [registered tests](DESIGN.md). Scores retain linkage
between markers and are descriptive.

The [template counts](outputs/templates.tsv), [individual screen results](outputs/candidates.tsv)
and [distinct core totals](outputs/core_summary.tsv) retain both the split
test and the stricter conflict check. The individual table includes every
split pass plus all nominated and control cases. The thinned DG grid
reuses the same people at fewer markers. Its [extra conflicts](outputs/calibration.tsv)
describe the risk of mistaking sparse compatibility for continuous
sharing. It cannot supply an independent replication of the original
dense-genome survey.

The [phase review](outputs/phase.tsv) uses the Genetic Kinship study 40
challenge configuration. The PDS layout takes a phased historical
diploid, an unphased modern diploid and the other person's unimputed
single alleles. The PDDS layout adds the second modern diploid. We
reverse the historical roles, record eligibility and report both pooled
and transversion classifications. Single raw alleles can sample either
copy. A raw disagreement alone cannot rule out a shared copy. The three
positive chromosome 4 controls cover 11,285,331–17,224,345 bp. For the
opposite-copy control through I14903 we restrict the same physical bounds
to 27.042–33 cM. All three positive controls passed the strict genotype
check and the opposite-copy control failed it. Continuous phase was
unresolved in the positive controls.

The follow-up restored all 141,028 aligned Bray sites, retaining the
original 95,988-site results. At the chromosome 6 lead we used unique
1000 Genomes identifiers to locate additional non-palindromic Bray
sites outside the 2M map. These markers were withheld from template
selection. They are linked to the discovery sites, and historical calls
on them still rely on imputation. The [withheld comparison](outputs/withheld.tsv)
reports every subset of the three leads. The [background](outputs/withheld_background.tsv)
includes every modern Bray pair with at least 90% joint coverage. The
European comparison measures opposing homozygotes at the same required
alleles. It does not reuse European data to assign a new significance level.
The [four-person check](outputs/copy_phase.tsv) uses the original map.
The four disagreement columns in [copy counts](outputs/copy_counts.tsv)
enumerate the fixed choices of phased historical copies across the interval.
Imputation switches can disrupt a fixed choice even on a true segment.

## Genome-wide search and follow-up

We used [genetic-network-discovery at revision 34c6ada](https://github.com/dgoldman0/genetic-network-discovery/tree/34c6adaa9d1aaac046e16e9f671979efd50e7a71)
with the experimental profile scanner and its built-in backward protocol.
The [prepared map and grids](outputs/backward_inputs.tsv) use the historical
network 18 background from the [backward placement workflow](../modern_placement/04_backward/README.md).
The genetic map for these windows differs from the imputation map used
for A. We compare their physical coordinates.

1. On each grid the toolkit nominates unrelated modern pairs and windows.
   It excludes estimated kinship of at least 0.0884, permits at most one
   opposing homozygote and requires at least 50 jointly called markers,
   90% completeness, five transversions, 32 resolved alleles and a log
   likelihood ratio of at least six in each half. On a chromosome the
   retained starts for a pair are at least 12 cM apart. The two query
   directions give the same count. We freeze one direction per unordered
   pair. [Coverage](outputs/feasibility.tsv) precedes this step.
2. The same starts enter `profile_scan.py scan` with the backward protocol.
   A resolved allele requires both calls and a dosage sum other than two.
   We count [callable comparisons](outputs/callable.tsv) after the historical
   frequency filter and require 25 historical observations and five
   transversions per half. A strong match requires a centered score of
   2.5 or more with a positive transversion score in each half. The
   scanner also checks the contributions of both alleles, tract support
   and transversion support before retaining an [entry](outputs/entries.tsv).
   The [earlier 305-person subset](outputs/prior_305.tsv) retains these
   entry criteria. The earlier pilot additionally required a random
   marker-split repeat in a different historical cohort. Its final
   decisions remain unchanged.
3. The toolkit's `routes` function receives the unchanged scanner entries
   projected onto each graph's roster, with the full matching coordinate map.
   We use the [frozen portable catalog](https://github.com/dgoldman0/genetic-networks/tree/5001e53e094191791c5f97add87f5ce69efc8c56/releases/fefae2d7bd6f2e565c8e517b74bc5ad549d04cba6f22e1f48071a6184967c15d)
   and keep the main Jewish panel, its 8 cM exploratory alternative and
   the alternative Levant panel separate. The toolkit maps measured
   endpoints by base pair onto the study map and retains at least 4 cM
   in common throughout. The [path table](outputs/paths.tsv) separates
   decreasing mean dates (allowing ties) from feasible calendar bounds.
   Neither criterion substitutes for strict date ordering in the next test.
4. For `extend`, only the chronology field of `backward-snowball-v1`
   changes, from period order to strict non-overlapping dates. For
   candidates reaching 1.5 in each half, the toolkit compares historical
   calls at sites outside the full 255,937-marker array union. The DG
   starting grid is contained in the Behar grid. We require 100 joint
   calls, 20 transversions, scores of at least 3 overall and 2 at
   transversions, positive scores in both halves and positive tract
   gains on both marker sets. The [opportunities](outputs/opportunities.tsv)
   include failures. In [passing paths](outputs/extensions.tsv),
   `already=1` means the target had already reached the original strong
   threshold before the remaining filters.
5. The toolkit's `exchange --test full` replaces the intermediate only
   inside the registered matching blocks, with the whole block required
   to remain later than the target. There must be at least five people
   including the intermediate. [Scope](outputs/exchange_scope.tsv)
   and [rates](outputs/exchange.tsv) record the exclusions, 999 draws
   and seed 1347. The comparison concerns the overall retained fraction.
6. We used `stage2_validate.py` on the [historical pairs](outputs/comparisons.tsv)
   in 18 distinct windows, including four control windows. The
   [653 possible peers](outputs/peer_candidates.tsv) pass the historical
   quality exclusions and the source annotation, have no reported family
   relationship or measured registry link or pedigree arm, and are outside
   the study group. Countries are fixed in [pairs.py](pairs.py). The
   toolkit selected [30 peers per pair](outputs/peers.tsv), comparing
   each endpoint with the closest 15 and those 15 with each other.
   The counts of equal or lower observed-to-expected mismatch ratios
   therefore have a denominator of 135. These comparisons share individuals.
   They do not define 135 independent trials. Italian peers predominate
   in several comparisons. Only one of the 30 for Erfurt–Sidon was from
   Lebanon. The peer results describe relative similarity within this
   pool and cannot establish geographic specificity.
7. The toolkit reports [substitution classes](outputs/substitutions.tsv),
   [direction and transversion checks](outputs/validation_summary.tsv)
   and [fixed-window results](outputs/tracts.tsv). The automatic tract
   search did not recover every control window. The fixed controls
   separated on both observed-to-expected ratios. We also counted
   direct high-confidence imputed conflicts by half, checked
   [allele orientation](outputs/historical_polarity.tsv) and compared
   with the [previously reported intervals](outputs/previous_segments.tsv).
   Earlier lists cover Levant–medieval Jewish and Sidon–medieval Jewish
   pairs only. Counts for other pairs have no corresponding prior survey.

## Running the study

The study uses existing public genotype caches on the compute host. No
new sequencing, imputation, catalog publication or private genomes are
required. The public cache layout and source filenames are in
[prepare.py](prepare.py) and the earlier raw loader named in the input
register. The scanner is run from its source checkout. The working
environment uses Python 3.11, NumPy 2.4.6, h5py and bcftools. Figure
rendering additionally uses Matplotlib.

For an exact replay use catalog release
`fefae2d7bd6f2e565c8e517b74bc5ad549d04cba6f22e1f48071a6184967c15d`.
The `current` labels in the input register refer to that snapshot. During
verification the catalog advanced to release `a3e4119d`. All three study
graphs remained byte-identical. Although the merged files changed, the
set of individuals with links or pedigree arms was identical, preserving
the peer exclusions.

From this directory, supply the public v66.p1 annotation, that release
directory and a fresh destination on the compute host. The
staging step reads the public tables and scripts in this repository.
Keep the remote host's existing public cache layout.

```sh
python3 -B register.py "$AADR_ANNOTATION" "$CATALOG_RELEASE"
rsync -rtR *.py run.sh work/source work/catalog outputs/samples.tsv "$DEST/"
```

On the compute host, from that destination, run `bash run.sh`. The script
uses at most ten parallel workers, limits numerical libraries to one
thread and starts the search only after the positive control passes.
Keep working genotypes and scanner directories on that host. Compare
the exported TSV files against [the saved digests](checksums.tsv).
With the compact tables in place, run `python3 -B verify.py` and
`python3 -B figure.py` locally. The standalone verifier checks source
tables in this checkout, result integrity, thresholds, denominators and
the reported decisions. Recreating genotype evidence requires the
compute-host inputs. A full replay from fresh working files took
2 minutes 45 seconds on GEEKOM. All 57 exported tables were byte-identical
to the original results.
