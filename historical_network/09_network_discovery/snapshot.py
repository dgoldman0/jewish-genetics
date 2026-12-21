"""Copy a compact, immutable release from the separate tool without executing its code."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
TOOL = "8f2e37bf5ff986b241e0b20c7f950274f7df1dcc"
STUDY = "7b2d8fdefc895ccc09aac6f6f9a7516c3bbcadfd"
BASE = "applications/jewish/outputs/"
FILES = ("batch", "summary", "handoff", "overlap", "directed", "held", "opportunities", "inventory", "inputs")
SNAPSHOT = {BASE+k+".tsv": ("sources" if k=="inputs" else k)+".tsv" for k in FILES}
REFERENCE = ("DESIGN.md", "FORMAT.md", "genetic_network/engine.py", "genetic_network/review.py",
             "applications/jewish/prepare.py", "applications/jewish/replay.py",
             BASE+"panel.jsonl", BASE+"replay.jsonl")


def materialize(repo, folder):
    folder.mkdir(parents=True, exist_ok=True)
    inventory = []
    for name in [*SNAPSHOT, *REFERENCE]:
        data = subprocess.check_output(["git", "-C", str(repo), "show", f"{TOOL}:{name}"])
        destination = SNAPSHOT.get(name, "reference")
        if name in SNAPSHOT:
            (folder/destination).write_bytes(data)
        inventory.append(dict(repository="genetic-network-discovery", revision=TOOL, source=name,
                              file=destination, size_bytes=len(data), sha256=sha256(data).hexdigest()))
    with (folder/"inputs.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, list(inventory[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(inventory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose an unused destination")
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        staged = Path(tmp)/"outputs"
        materialize(args.tool, staged)
        staged.rename(args.out)
