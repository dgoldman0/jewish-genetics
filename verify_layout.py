"""Audit study locations, historical source identities and portable catalog paths."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import subprocess

from study_paths import ROOT, MOVED, PINS, current, original, registered_metadata

BEFORE = "eb9e701ba4278a4897f1f8f0f9f463ddbd8c0a6e"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def git(*args, **kwargs):
    return subprocess.check_output(["git", "-C", ROOT, *args], **kwargs)


def paths():
    require(len(rows(ROOT/"study_paths.tsv")) == len(MOVED) == len(set(MOVED.values())), "Duplicate location")
    for old, new in MOVED.items():
        require(original(new) == old and current(old) == new, old)
        require((ROOT/new/"README.md").is_file() and not (ROOT/old).exists(), new)
    print(f"Verified {len(MOVED)} study locations.")


def sources():
    require(len(PINS) == len(rows(ROOT/"relocated_code.tsv")), "Duplicate code pin")
    for name, pin in PINS.items():
        require(Path(name).suffix in (".py", ".md"), name)
        data = git("show", BEFORE + ":" + name)
        expected = (len(data), sha256(data).hexdigest())
        require(expected == (int(pin["bytes"]), pin["sha256"]), name)
        require(registered_metadata(ROOT/current(name)) == expected, current(name))
    print(f"Verified the original and current hashes of {len(PINS)} scripts and documents.")


def registry(catalog):
    records = rows(ROOT/"network_registry/sources.tsv")
    for field in ("file", "path"):
        require(len(records) == len({r[field] for r in records}), field)
    for row in records:
        path = ROOT/row["path"]
        require(path.is_file() and path.resolve().is_relative_to(ROOT/"network_registry"), path)
    preview = rows(ROOT/"network_registry/lineages/outputs/sources.tsv")
    dest_map = {(r["name"], r["role"], r["repository"], r["file"]) for r in records}
    for row in preview:
        require((row["name"], row["role"], row["repository"], row["file"]) in dest_map, row["file"])
    if catalog:
        actual = [r for r in rows(catalog/"sources.tsv") if r["repository"] == "jewish-genetics"]
        require(sorted(records, key=lambda r: r["file"]) == sorted(actual, key=lambda r: r["file"]),
                "Different public sources in the portable catalog")
    print(f"Verified {len(records)} registry paths and {len(preview)} lineage destination bindings.")


def migration():
    """One-time comparison against the last tree before the registry moved."""
    files = {}
    for line in git("ls-tree", "-r", BEFORE, "--", *MOVED).decode().splitlines():
        fields, name = line.split("\t", 1)
        dest = current(name)
        require(original(dest) == name and (ROOT/dest).is_file(), name)
        if not name.endswith((".py", ".md")) or "/outputs/" in name:
            files[dest] = fields.split()[2]
    data = "".join(name + "\n" for name in files).encode()
    hashes = git("hash-object", "--stdin-paths", input=data).decode().splitlines()
    for name, digest in zip(files, hashes, strict=True):
        require(digest == files[name], name)
    print(f"Verified {len(files)} unchanged files, including {sum('/outputs/' in f for f in files)} in outputs/.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, help="checkout of genetic-networks")
    parser.add_argument("--migration", action="store_true", help="compare all relocated data with the pre-move tree")
    args = parser.parse_args()
    paths()
    sources()
    registry(args.catalog)
    if args.migration:
        migration()
