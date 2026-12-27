"""Build portable manifests for the public outputs and study dependencies."""
from pathlib import Path
from hashlib import sha256
import csv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/"outputs"


def read(path):
    with path.open(encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError(path)
    return rows


def save(name, rows):
    with (OUT/(name+".tsv")).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def entry(path, source):
    return dict(input=str(path.relative_to(ROOT)), source=source, bytes=path.stat().st_size,
                sha256=sha256(path.read_bytes()).hexdigest())


def finish():
    sources = read(OUT/"sources.tsv")
    files = sorted(HERE.glob("*.py"))
    docs = ["DESIGN", "EXPLORATORY", "ENDPOINTS", "GAP", "CONFIDENCE"]
    files.extend(HERE/(d+".md") for d in docs)
    save("inputs", sources + [entry(f, "Chromosome 6 analysis") for f in files])
    paths = [p for p in sorted(OUT.glob("*.tsv")) if p.stem!="checksums"]
    paths.append(HERE/"figures/matches.png")
    save("checksums", [entry(f, "Chromosome 6 results") for f in paths])


if __name__=="__main__":
    finish()
