"""Pins and small tables shared by the Study 11 preparation steps."""
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "08_silk_road_af_calibration"
OUT = HERE / "outputs"
RELEASE = "0974284a9c9df601ad31f48300975ce74960f6c7f20a62426494767354c661af"
STUDY08 = "142116b5a2f3465fa4e4e161b7d9c1878016a4a7"
SCRIPT = "c6cd25743a9ac4be8d70fced52eb44d8a03fd48af18b2558fa72b4489be9e151"
REGISTRY = {
    "counts.tsv": "ebf964e36c500c5020ee0b1026e7c78b9638f3a4a075d890e79456ce7c0c2999",
    "merged.jsonl": "ddc27c724460405c88fc32810012216f07e2fcada14cf7a2c88275561881e4da",
    "context/merged/historical_profiles.tsv": "78c8f05d9f8f79e23909b6f78ee86036b2a53937ba92750bde157b67d9a19e9b",
    "context/merged/date_overrides.tsv": "df15ab0e3cc479ce2acdd502e9d61f2e0dc37f161fdebd21c53f32c3a6889807",
}
BUNDLE = {
    "panel.tsv": "32ddf4856c1edd2e4b901481b05c136603285ef74da678d7bde9e6bc97f1355f",
    "markers.snp": "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0",
    "panel.npz": "b7cc0953ab5c97bc1aacbe3fd5a383a9549632a1a3c70de3e677f737b0c80559",
    "merge_manifest.tsv": "c41a6c5398a931f40d930577658fd0fa0fa7b160afcc987c57f6c145316c4789",
}
POLAND = PREVIOUS.parent / "05_eastern_routes/outputs/roster.tsv"
WINDOWS = "dd5cb6f86df7b5398ecdbe3eb5c4f17c479f792f37ca73be562bf6b16a6e669f"
ROSTER = "25e8669a9e4fbd85e602398e89a4897e75cf499d0c9139f67b5c8b39a6d55537"
SOURCES = "69ec4a84062e1b4cd286cf776b9c9638619c2d2e71d1e6171ae91a848c19879c"
CARRIERS = "04355792bc0dfcfa41abd401b823e6f70dce8450807badc446ebe424570c0e97"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    rows = list(rows)
    require(rows, f"Empty table {path.name}")
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        table = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def record(path, identifier, source):
    return dict(file=identifier, source=source, bytes=path.stat().st_size, sha256=digest(path))


def earlier():
    return {r["source"].split()[0]: r for r in read(PREVIOUS / "outputs/inputs.tsv")}


def reserve_mask(chrom, bp, cm, indices, c, lo, hi, bin_id):
    """Apply the original long-range masks and both boundaries of a discovery window."""
    pos = bp[indices]
    inside = ((chrom[indices] == c) & (pos >= lo) & (pos <= hi) & (cm[indices] // 6 == bin_id))
    if c == 6:
        inside &= (pos < 25_000_000) | (pos > 35_000_000)
    if c == 8:
        inside &= (pos < 7_000_000) | (pos > 13_000_000)
    return inside
