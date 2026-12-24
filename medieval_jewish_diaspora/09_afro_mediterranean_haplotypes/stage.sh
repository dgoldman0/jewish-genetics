#!/usr/bin/env bash
# Stage read-only snapshot of public 19-panel genetic-networks release metadata.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
root=$(cd ../../.. && pwd)

registry="ef9e070c57a09fedda499549e540e44bf545d420"
collection="cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a"

rm -rf work/refs work/refs.sha256
mkdir -p work/refs

git -C "$root/genetic-networks" archive "$registry:releases/$collection" \
    merged.jsonl counts.tsv membership.tsv identities.tsv manifest.tsv \
    | tar -x -C work/refs

(cd work/refs && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum) > work/refs.sha256
echo "Staged $(wc -l < work/refs.sha256) public reference files into work/refs/"
sha256sum DESIGN.md work/refs.sha256
