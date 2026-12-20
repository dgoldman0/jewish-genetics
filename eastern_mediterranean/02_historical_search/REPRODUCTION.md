# Reproducing the historical comparisons

The [initial design](DESIGN.md) fixes the geography, date groups, assay and quality rules, marker stability threshold and six controls. The [nested comparison](NESTING.md), [direct search](DIRECT.md), [repeat check](REPEAT.md) and [matched comparison](BACKGROUND.md) were specified successively as results became available. Each states the observations already known. The [manifest](outputs/inputs.tsv) binds the plans, the pilot, the ancestral data extracts, the additional 2M files, the literature files and the method revision. All analyses use public historical data.

## Local audit

Run from this study directory with Python 3.10 or later. The default audit needs only the standard library, Git and the repository history. It checks the pilot and study revisions, every pair's eligibility code, coverage totals, selected sets, interval decisions, forward and reverse digests, reference exclusions, six controls, all reported tables and the exact windows repeated between panels. It recomputes the maximum support over admissible starts for each 12 centimorgan window from the saved marker trials. The optional checks also reconstruct the census from the release, verify the sister repository and read the original publications.

```sh
python3 -B verify.py
python3 -B sources.py --fetch
python3 -B verify.py --method "$KINSHIP_REPO" --anno "$PUBLIC_ANNO" --literature
```

Set `KINSHIP_REPO` to a checkout of Ancient DNA Cross-Site Kinship containing revision ffcf18b. Set `PUBLIC_ANNO` to the v66.p1 1240K public annotation file. The source check downloads 2.52 MB from PubMed Central, verifies three hashes and extracts only the Sveta Ana comparisons. The Syrian article and site descriptions were also read directly.

## Workstation run

Prepare an empty staging directory. The collector reconstructs the public register at its recorded revisions and fetches the pinned method files from local Git objects. Copy this small directory to a fresh working directory on the compute host.

```sh
python3 -B collect.py --method "$KINSHIP_REPO" --anno "$PUBLIC_ANNO" --out work/stage
```

In the staged directory, use the historical public matrix and SNP file at the relative paths for `matrix` and `snp` in `base/modern_placement/04_backward/outputs/inputs.tsv` beneath `PUBLIC_CACHE`. Set `PUBLIC_2M` to the compressed 2M TGENO archive. Place its matching `v66.p1_2M_compatibility.aadr.patch.PUB.ind` next to it. These files must match the manifest, including the compressed archive digest. Use Python with NumPy and SciPy, GCC, G++ and zstdcat. The historical screen uses two workers. The direct and matched comparisons use up to four.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B compute.py --cache "$PUBLIC_CACHE" --archive "$PUBLIC_2M"
nice -n 15 python3 -B nesting.py
nice -n 15 python3 -B direct.py
nice -n 15 python3 -B repeat.py
nice -n 15 python3 -B contextual.py
```

The archive contains 23,098 rows. The extraction streams the compressed file once after checking its digest. It checks every reused AADR genotype row in this census against the existing packed matrix on 1,145,078 GRCh37 autosomal loci, then verifies the historical quality decisions. The seven Tàrrega rows come from the separately called public register. The number of markers retained for scoring varies by panel because the method learns frequency and minimum call count from each panel.

The initial fits ran in 137 seconds on GEEKOM, the nested comparisons in 64 seconds, the direct search in 137 seconds, the repeats in 31 seconds and the reference checks in 59 seconds. Elapsed times include reverse runs where specified and exclude staging and copying. The largest reported process resident set was 3.38 GiB. This measure does not sum concurrent workers. No new sequencing reads were acquired.

Return only the staged `outputs/` tables to this study's output directory. Regenerate the local summaries and run the checks.

```sh
python3 -B tabulate.py
python3 -B sources.py --fetch
python3 -B verify.py --method "$KINSHIP_REPO" --anno "$PUBLIC_ANNO" --literature
```

## Reading the tables

* [People](outputs/people.tsv) retains selections, alternative assays, failures, dates, coordinates, original family text and source accessions. The supplementary panel includes only Kulubnarti. Its cemeteries R and S share a settlement. The archive label and coordinates for Tell Qarassa conflict with the excavation report and are retained solely as source fields. The study suppresses calculated distances there.
* [All fits](outputs/summary_all.tsv) counts different people and pairwise opportunities in each fit. The [breakdowns](outputs/comparisons.tsv) use overlapping categories. The western group is a comparison panel. The eastern side of the last fit also includes the Nubian supplement. The “examined” column counts explicit segment tests in the search and diagnostic checks. The separately sampled comparison families serve only to assess background. “Stable” counts pairs passing the priority rule among those examined. “Density” uses the alternate selections and its own best window.
* Each panel's `status.tsv` stores the upper triangle in roster order. Each character refers to the next person to the right. The symbols s, o, p, i, u and d denote scored, insufficient overlap, too few peers, iteration limit, unstable prediction and damage restriction, respectively. The last person has a dash. [Full-screen digests](outputs/fits.tsv) bind the large unabridged pair tables on the compute host. The local audit can verify denominators and selected scores. Verifying every unselected numerical score requires the full run.
* Each panel's `selected.tsv` and `pairs.tsv` contain regional selections and interval outcomes. The `nested/` directory holds the original adaptive decisions and the union of initial selections. Additional measurements reside in `nested/extra/`, `direct/` and `repeat/`. A diagnostic test bypasses initial selection. The [review](outputs/review.tsv) includes all initial selections by any method, annotated pairs, named controls and additional joint intervals. Coordinates are approximate and distances use a spherical Earth.
* The [changes](outputs/changed.tsv) and [transitions](outputs/transitions.tsv) compare identical pairs between successive panels. The [recurrence table](outputs/recurrence.tsv) keeps the first successful priority window fixed. A zero with no draws denotes failure at the baseline step.
* [Background ranks](outputs/background.tsv) and [comparison pairs](outputs/reference_pairs.tsv) preserve the matched and coverage-only comparisons. Length in centimorgans averages retained hundredths of a centimorgan over 20 draws. The wider routing flag uses the sibling method's more permissive genome-wide criteria for the target alone. It confers no primary selection. [Chromosome totals](outputs/chromosomes.tsv) and [partitions](outputs/partitions.tsv) compare observed mismatches with the regional expectation on the same marker set. The ratio is observed divided by expected.
* [Sveta Ana](outputs/sveta_ana.tsv) links the pilot-period segment results to Table 4 of the original Balkan study. In the source study, READ means Relationship Estimation from Ancient DNA. The individual grave dates in Table 1 and the later AADR contextual dates remain separate.
