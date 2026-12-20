# Reproducing the eastern Mediterranean pilot

## Compact audit

Use Python 3 from this directory in the Jewish Genetics checkout. The audit reads the registered study revisions through Git. The second command also verifies the archived cross-site software and the public AADR v66.p1 annotation file. Set `AADR_ANNO` to that file.

```sh
python3 -B verify.py
python3 -B verify.py --method ../../../adna-cross-site-kinship --anno "$AADR_ANNO"
```

The audit checks the eligible roster, scores and exclusions for each unordered pair. It counts marker selections covering the complete reported interval directly from the [480 draw records](outputs/stability/draws.tsv), including the matched marker-count controls. It checks the comparison against the archived [17 matches](outputs/matches.tsv), modern interval selection, group denominators and split results. It rebuilds [the summary](outputs/comparisons.tsv), [family review](outputs/families.tsv), [Norwich exclusions](outputs/prior_norwich.tsv) and [modern leads](outputs/modern_review.tsv) from the compact records. The genotype calculations require the separate workstation run.

## Public sources and computation

The [historical manifest](outputs/inputs.tsv) and [extension manifest](outputs/diaspora/inputs.tsv) record the exact source revisions and digests. The historical screen uses the general stability procedure at revision `ffcf18b` of Ancient DNA Cross-Site Kinship. The adapter exports the full denominator, including unscored comparisons, and uses the original regional model, trigger, segment assessment, randomized selections and matched marker-count controls. The script checks the original genome build and autosomal map. It matches the 1,145,078 strand-unambiguous markers against the public allele file in order. The assembled panel retains 598,326 positions including 100,363 transversions after the software's marker filters. [Panel files](outputs/stability/inputs.tsv) and [selection settings](outputs/stability/method.tsv) have separate records.

The [previous placement inputs](../../modern_placement/04_backward/outputs/inputs.tsv) supply the relative filenames under `PUBLIC_CACHE`. This pilot needs the public historical matrix, the AADR marker map and the Behar 2013 Estonian Biocentre array files, identified by keys `matrix`, `snp`, `bed`, `bim`, `fam` and `tsv`. The two archived matches use the earlier participant codes. The new search assigns local codes in [its own participant table](outputs/diaspora/panel.tsv). Use the relevant table for each study. The codes have no meaning across tables.

To prepare a clean directory on the machine holding the two Git checkouts, run the following command with a fresh path for `STAGE`. Transfer that directory to a separate workspace on the compute host. No historical or modern genotype files are copied into Git.

```sh
python3 -B prepare.py --method ../../../adna-cross-site-kinship \
  --anno "$AADR_ANNO" --out "$STAGE"
```

On the compute host, set `HISTORY_PYTHON` to a Python interpreter with NumPy and SciPy. The modern scripts use `ARRAY_PYTHON` with NumPy, SciPy and h5py. GCC and G++ compile the registered kernels. Use the staged directory as the working directory. The workspace holds all temporary data and software. The last command verifies the committed modern selection digest before it reads historical genotype calls for the extension.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 "$HISTORY_PYTHON" -B run.py --cache "$PUBLIC_CACHE" --mode historical
nice -n 15 "$ARRAY_PYTHON" -B run.py --cache "$PUBLIC_CACHE" --mode modern
nice -n 15 "$ARRAY_PYTHON" -B diaspora.py --cache "$PUBLIC_CACHE"
nice -n 15 "$ARRAY_PYTHON" -B diaspora.py --cache "$PUBLIC_CACHE" \
  --test 43f997e1c5c40f6270af5b57269409dabc77955579da65199f175b6f7cf17a70
```

The [modern interval table](outputs/diaspora/starts.tsv) follows the original selection procedure through removal of overlapping windows within a pair. It retains all remaining windows for this smaller panel. The full historical test requires 25 observed sites and five transversions in each half of the interval, a standardized score of at least 2.5 and a positive transversion score in each half. Priority requires positive likelihood gains using all markers and transversions and a maximum sharing probability of at least 0.5 in each half. Both allele orientations must contribute positive evidence for balance. The two marker subsets apply the same coverage and score requirements separately. Simulated recoveries in the [summary](outputs/diaspora/summary.tsv) count the score checks before priority and balance. The observed replication rule also requires full-data priority and balance.

## Verification on the workstation

The GEEKOM ran the historical test with two workers and the modern selection with up to four low-priority threads. A fresh repetition took 15.77 seconds for the historical test and reversed selection replay, 7.22 seconds for the archived modern leads, 6.12 seconds for the new selection and 22.23 seconds for historical scoring of those intervals. Peak process resident memory across the four invocations was about 2.34 GiB. These measurements cover already prepared public data. No raw sequence acquisition or imputation was involved.

Every workstation table agreed byte for byte across fresh runs. To compare a reproduction without overwriting any committed files, bring back the compact workstation `outputs` directory as `REBUILT`. Run this check in the original study directory. The four local tables are covered by the compact audit above.

```sh
python3 -B - "$REBUILT" <<'PY'
from pathlib import Path
import sys
new = Path(sys.argv[1])
local = {"comparisons.tsv", "families.tsv", "prior_norwich.tsv", "modern_review.tsv"}
expected = {p.relative_to("outputs") for p in Path("outputs").rglob("*.tsv") if p.name not in local}
assert expected == {p.relative_to(new) for p in new.rglob("*.tsv")}
for name in expected:
    assert (new/name).read_bytes() == (Path("outputs")/name).read_bytes(), name
PY
```
