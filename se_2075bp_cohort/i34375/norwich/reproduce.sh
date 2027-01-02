#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
: "${JEWISH:?Jewish genetics checkout}" "${AKBARI:?Akbari intake directory}" "${REGISTRY:?Genetic Networks checkout}"
: "${DISCOVERY:?Discovery source}" "${ARCHIVE:?Pinned catalog directory containing store}" "${PATTERN_SOURCE:?Pattern Atlas reader source}"
export JEWISH AKBARI DISCOVERY REGISTRY ARCHIVE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export SWEEP=${SWEEP:-"$PWD/../work/sweep"}
export PYTHONPATH="$PWD/..:$AKBARI:$DISCOVERY"
PY="$JEWISH/.venv_study3/bin/python"
kit="$JEWISH/.venv_toolkit/bin/python"
run() { nice -n 15 "$@"; }
run "$kit" -B -c 'from common import versions; versions()'
run "$PY" -B -c 'from common import versions; versions()'
release=5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2
bundle=8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33
PANEL=$(run "$PY" -B "$REGISTRY/genotype_bundle.py" "$REGISTRY/releases/$release" --bundle-id "$bundle")
export PANEL
test -s "$SWEEP/bundle_full_mj/panel.npz"
mkdir -p work/{support,results}
cp ../outputs/{people,inputs,modern_candidates,checksums,prior,windows}.tsv work/support/
export SCREEN_TABLES=${SCREEN_TABLES:-"$AKBARI/screen/outputs"}
MEDIEVAL_TABLES=${MEDIEVAL_TABLES:-"$JEWISH/medieval_jewish_kinship/outputs"}
cp "$SCREEN_TABLES"/{joint_leads,tracts}.tsv work/support/
cp "$MEDIEVAL_TABLES"/stage4{e_multicarrier_hubs,e_loci_copies_audit,e_junctions_breakpoints_audit,f_modern_carriers_detail}.tsv work/support/
export PATH="$JEWISH/tools/mamba_bio/bin:$JEWISH/tools/mamba_sra/bin:$PATH"
raw=../work/reads/ERR9847115.sra
echo "5e9bb7ce00fa46136c110837d072d3db3554764a6b7e4a970ce204a0c268af1a  $raw" | sha256sum -c -
if [[ ! -s work/reads/I14903.4.bam.bai ]]; then
  mkdir -p work/reads
  nice -n 15 sam-dump --header --aligned-region "4:5900000-18100000" "$raw" | nice -n 15 samtools view -bh - | nice -n 15 samtools sort -o work/reads/I14903.4.bam -
  nice -n 15 samtools index work/reads/I14903.4.bam
fi
nice -n 15 samtools view -c work/reads/I14903.4.bam
for step in prepare reconstruct junction survey distinguish power; do
    run "$PY" -Bu "$step.py"
done
PYTHONPATH="$PATTERN_SOURCE:$PYTHONPATH" run "$PY" -Bu atlas.py
run "$PY" -BS verify.py work/results
