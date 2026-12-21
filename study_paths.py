"""Locate the files named in pre-move manifests without changing the records."""
import csv
from hashlib import file_digest, sha256
from pathlib import Path
from shutil import copyfile

ROOT = Path(__file__).resolve().parent


def _rows(name):
    with (ROOT / name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


MOVED = {r["registered"]: r["current"] for r in _rows("study_paths.tsv")}
PREVIOUS = {dst: src for src, dst in MOVED.items()}


def _translate(path, lookup):
    parts = str(path).split("/", 2)
    folder = "/".join(parts[:2])
    return "/".join([lookup.get(folder, folder), *parts[2:]])


def current(path):
    """Resolve a repository-relative name in a saved manifest."""
    return _translate(path, MOVED)


def original(path):
    """Use the name at registration for a Git object or historical manifest."""
    return _translate(path, PREVIOUS)


PINS = {r["registered"]: r for r in _rows("relocated_code.tsv")}
# The regional studies also run in a standalone directory on a compute host.
# Their existing work/source or work/stage bundle travels with the source files.
WORKER = ROOT / "study.txt"


def stage_support(directory, study):
    """Include the lookup tables when preparing an isolated regional replay."""
    target = directory / "study_paths"
    target.mkdir(parents=True, exist_ok=True)
    for name in ("study_paths.py", "study_paths.tsv", "relocated_code.tsv"):
        copyfile(ROOT / name, target / name)
    (target / "study.txt").write_text(study.relative_to(ROOT).as_posix(), encoding="utf8")


def _source_name(path):
    if WORKER.is_file():
        # work/{stage,source}/study_paths is three levels below the study.
        base = ROOT.parents[2]
        if path.is_relative_to(base):
            return original(Path(WORKER.read_text(encoding="utf8")) / path.relative_to(base))
    elif path.is_relative_to(ROOT):
        return original(path.relative_to(ROOT))
    return None


def registered_metadata(path):
    """Rebuild a frozen manifest, checking the current file before using its old identity."""
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    size = path.stat().st_size
    name = _source_name(path)
    if name in PINS:
        pin = PINS[name]
        if (size, digest) != (int(pin["current_bytes"]), pin["current_sha256"]):
            raise ValueError(f"Changed after relocation: {path}")
        return int(pin["bytes"]), pin["sha256"]
    return size, digest


def check_revision(path, data):
    """Verify that the registered file is the one retrieved from its pinned Git revision."""
    if registered_metadata(path) != (len(data), sha256(data).hexdigest()):
        raise ValueError(f"Different registered source: {path}")
    return sha256(data).hexdigest()
