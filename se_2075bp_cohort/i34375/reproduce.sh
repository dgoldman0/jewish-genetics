#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
: "${JEWISH:?public study repository}" "${REGISTRY:?Genetic Networks}" "${DISCOVERY:?Genetic Network Discovery}"
: "${AKBARI:?Directory with the original Akbari capture intake}"
export JEWISH REGISTRY DISCOVERY AKBARI
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PATH="$JEWISH/tools/mamba_bio/bin:$JEWISH/tools/mamba_sra/bin:$PATH"
kit="$JEWISH/.venv_toolkit/bin/python"
py="$JEWISH/.venv_study3/bin/python"
run() { nice -n 15 "$@"; }
mkdir -p work/results
step=${1:-all}
case "$step" in
    all|reads|prepare|rebuild|kinship|diploid|copies|modern|collect) ;;
    *) echo 'Choose all, reads, prepare, rebuild, kinship, diploid, copies, modern or collect' >&2; exit 2 ;;
esac
export SWEEP=${SWEEP:-"$PWD/work/sweep"}
kinship=${KINSHIP_DIR:-work/kinship}
if [[ $step == reads || $step == all ]]; then
    run bash reads.sh work/reads
fi
if [[ $step == prepare || $step == all || $step == rebuild ]]; then
    release=5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2
    bundle=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
    BUNDLE_DIR=$(run "$kit" -B "$REGISTRY/genotype_bundle.py" "$REGISTRY/releases/$release" --bundle-id "$bundle")
    export BUNDLE_DIR
    if [[ $SWEEP == "$PWD/work/sweep" ]]; then
        if [[ ! -s "$SWEEP/bundle_full_mj/panel.npz" ]]; then
            PYTHONPATH="$DISCOVERY" run "$kit" -Bu rebuild.py panel
        fi
        if [[ ! -s "$SWEEP/fit_full_mj/embedding.npz" ]]; then
            PYTHONPATH="$DISCOVERY" run "$kit" -Bu rebuild.py fit
        fi
    fi
    if [[ $step == rebuild ]]; then exit 0; fi
    run "$py" -B - <<'PYTHON'
import h5py
from common import MJ, WORK
with h5py.File(MJ/'ch22.h5') as f:
    ids = [s.decode() for s in f['samples'][:] if s != b'I14852.AG']
(WORK/'imputed_order.txt').write_text('\n'.join(ids)+'\n')
PYTHON
    run "$kit" -Bu common.py
fi
if [[ $step == kinship || $step == all ]]; then
    sweep="$SWEEP"
    (
        export PYTHONPATH="$DISCOVERY" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
        run "$kit" -B -c 'from common import versions; versions()'
        run "$kit" -Bu -m tools.stage2_validate --bundle "$sweep/bundle_full_mj" \
            --embedding "$sweep/fit_full_mj/embedding.npz" --pairs-tsv work/pairs.tsv \
            --out "$kinship" --het-policy reject --no-region-exclusions --peer-k 30 \
            --peer-min-snps 200000 --peer-min-ratio 0.94 --peer-exclude-col source_group=medieval_jewish \
            --peer-exclude-col tv_only_guard=1 --peer-exclude-col identity_held=1 \
            --peer-exclude-col unrelated_set=0 --null-peers 15 --min-cm 8.0 --peer-ratios adjusted \
            --with-pedigree-model --with-genetic-kinship --loco --workers 3
    )
    cp "$kinship"/{validation_summary,tracts,substitutions,peers}.tsv work/results/
fi
if [[ $step == diploid || $step == all ]]; then
    run "$py" -Bu diploid.py
fi
if [[ $step == copies || $step == all ]]; then
    run "$py" -Bu test_models.py
    run "$py" -Bu copies.py
    run "$kit" -Bu observed.py
    run "$py" -Bu sensitivity.py
fi
if [[ $step == modern || $step == all ]]; then
    run "$py" -Bu modern.py
    run "$py" -Bu concordance.py
fi
if [[ $step == collect || $step == all ]]; then
    grep -v '^elapsed_seconds' "$kinship"/stage2_manifest.tsv >work/results/stage2.tsv
    awk 'FNR==1 && NR!=1 {next} {print}' work/base.tsv work/diploid_inputs.tsv \
        work/read_inputs.tsv work/array_inputs.tsv work/gh_inputs.tsv >work/results/inputs.tsv
    run "$py" -Bu families.py work/results
    run "$py" -Bu verify.py work/results
fi
