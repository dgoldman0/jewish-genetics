# Reproducing the chromosome 3 audit

Run `python3 -B verify.py` from this directory with Python 3.11 or later. This compact check requires only the standard library and the repository tables. It reconstructs the [manifest](outputs/inputs.tsv) and [proposal history](outputs/proposals.tsv), checks the earlier decisions and sample records, sums the score components, verifies control eligibility from the saved counts and tests the registered criteria. Regenerating markers and simulations requires the public caches below.

## Inputs and prior evidence

The [design](DESIGN.md) in commit `7b803ca` follows inspection of coverage and prior results. The [score decomposition](REUSE.md) in commit `4dc016f` follows the first simulations. The earlier queue and network remain unchanged.

* [Modern starts](../../modern_placement/08_single_seed/outputs/entries.tsv) identify each pair on each window. The [historical paths](../../modern_placement/08_single_seed/outputs/anchor_paths.tsv) use ancient calls outside the union of the aligned modern arrays, with estimated allele frequencies from 0.05 through 0.95. In [the original comparison](../../modern_placement/04_backward/extend.py) the donor pool includes the focal person. Both records have one score at least as strong on both measures, contributed by the focal person. A pool smaller than five receives no empirical tail estimate.
* The [historical roster](../../modern_placement/04_backward/outputs/quality.tsv) records GRCh37 eligibility. The [Erfurt record](../07_erfurt_zeytinliada/outputs/burials.tsv) combines 1240k and Twist capture. I14741 has an archive damage estimate of 0.064 and mitochondrial consensus agreement of 0.973–0.989. [QED-7](../14_independent_search/outputs/lebanon.tsv) has 1.55-fold nuclear shotgun depth and published mitochondrial contamination of 0–2%. Her archive row lacks mitochondrial and damage estimates. The [source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6506814/) describes end trimming and base quality filters. These checks use the released single-allele calls. The published 237–389 CE range and the archive's 246–405 CE range are separate calibrations.
* The [regional comparisons](../04_erfurt_connections/outputs/direct/pairs.tsv) and [short scan](../04_erfurt_connections/outputs/short.tsv) are distinct. The [combined survey](../../diaspora_survey/REPRODUCE.md) stores pair status as a triangle in roster order. Its code `s` means the pair was scored and fell outside both selection thresholds.
* For the pinned regional engine use the two source files under `03_adaptive_kinship` at [revision a17edcf](https://github.com/dgoldman0/adna-cross-site-kinship/tree/a17edcfdd4a64b33bf849d6ce3001c61ebfd8793/03_adaptive_kinship). The manifest records versions and SHA-256 digests. Rebuild the [original regional inputs](../04_erfurt_connections/REPRODUCTION.md), the [expanded panel](../../diaspora_survey/REPRODUCE.md) and the [modern masks](../../modern_placement/08_single_seed/REPRODUCE.md) only if the prepared public files are unavailable.

## Computation

Use a repository checkout on the compute host. The environment variables point to the directory containing the two source files (`METHOD`), the regional work directory with `pilot.snp` and `wide/panel.npz` (`WIDE`), the public AADR v66.p1 map directory (`ARCHIVE`), the survey work directory with `all.npz` (`SURVEY`) and the single-person search's `work/prepared` directory (`PREPARED`). The public cache files must match the input manifest. The compute run used Python 3.11.18, NumPy 2.4.6 and G++ 15.2.0.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B verify.py
nice -n 15 python3 -B measure.py --method "$METHOD" --wide "$WIDE" \
  --archive "$ARCHIVE" --survey "$SURVEY" --prepared "$PREPARED" --out work/replay
for table in coverage recovery background contributions
do
  cmp "work/replay/$table.tsv" "outputs/$table.tsv"
done
```

The original map places each marker on the genetic scale used in the proposals. The survey map uses different genetic coordinates. Match the 1,145,078 original positions on chromosome and physical position, verify allele order and check all common calls for both women and every reference. Interpolate the original genetic map linearly by physical position within each chromosome for the 98,453 other positions. These positions are A/T or C/G transversions. Use the same chromosome 6 and 8 exclusions throughout.

The [original reference lists](../04_erfurt_connections/outputs/short_references.tsv) leave 42 representatives in the mixed panel and 21 in the Levantine panel after removing both target families. Each site needs at least 14 reference calls including at least two of each allele. Retain positions at least 0.02 cM apart on each grid separately. Tàrrega samples contribute only where their original calls exist. Check the original genome-wide counts of 59,287, 24,772 and 37,981 retained sites, occupied bin totals and the absence of qualifying calls before simulating.

## Reading the results

The [coverage table](outputs/coverage.tsv) counts positions before and after reference and spacing filters. The [contributions](outputs/contributions.tsv) sum signed natural log likelihood ratios for one shared copy against background. The `array` group includes positions on either aligned modern array, regardless of which positions informed a particular start.

In the [trial table](outputs/recovery.tsv), `copies` specifies whether both simulated individuals carry one common copy throughout the span. At each retained site the model draws a frequency from the beta posterior with half an observation added per allele, draws diploid genotypes under that condition and samples one allele per individual. It holds missingness and flanking observations fixed. The scan columns `any`, `half` and `full` count recoveries according to the largest overlap of a single qualifying call. The additional-marker tests use a fixed span alone. Their scan columns are unavailable.

The observed score sums evidence at the specified sites. Empty bins contribute no observations to that sum and break the discovery scan. The two rank counts compare simulated scores with the observed score. The `above_null95` count compares simulated scores with the background 95th percentile for that arm and span. Its one-copy fraction measures the sensitivity of that single test. The joint three-criterion decision has no estimated power. The two reference analyses share observations. The [other chromosomes](outputs/background.tsv) supply 13 eligible mixed-reference windows and 20 Levantine-reference windows, with a separate minimum site count for each.

The full replay took 11.86 seconds and peaked at 757,708 KiB on GEEKOM. All four measurement tables matched byte for byte. The compact audit also passed on both machines.
