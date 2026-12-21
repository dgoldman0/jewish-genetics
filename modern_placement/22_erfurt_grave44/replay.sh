#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
dest="${1:?use a fresh audit directory name}"
[[ "$dest" =~ ^[a-zA-Z0-9_-]+$ ]]
mkdir "work/$dest"
bash run.sh prepare.py "$dest/prep"
for job in markers interval fit copies; do
    bash run.sh "$job.py" "$dest/prep" "$dest/$job"
done
for f in work/"$dest"/*/*.tsv; do
    name=$(basename "$f")
    cmp "$f" "outputs/$name"
    echo "verified $name"
done
