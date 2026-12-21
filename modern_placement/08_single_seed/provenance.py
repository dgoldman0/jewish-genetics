"""Identify public data, verified historical measurements and all code used by the search."""
import sys
from fileset import HERE, ROOT, PRIOR, NETWORK, OUT, digest, read, require, save
sys.path.insert(0, str(ROOT))
from study_paths import original, registered_metadata


def inputs():
    prior = PRIOR/"outputs/inputs.tsv"
    require(digest(prior) == "cd4dc0ad61cb4303cd014a77eb41ba07f1a8edc8085789d63ceb71ba9ab055a8", "inputs")
    for row in read(prior):
        if row["location"] == "repo":
            path = ROOT/row["source"]
            require(path.stat().st_size == int(row["size_bytes"]) and digest(path) == row["sha256"], path)
        yield row
    for base, source, names in [
        (PRIOR, "Backward search 304da04", [
            "DESIGN.md","common.py","pairs.cpp","direct.cpp","prepare.py","modern.py","history.py",
            "historical_screen.py","extend.py", "outputs/quality.tsv","outputs/hits.tsv","outputs/masks.tsv",
            "outputs/paths.tsv","outputs/frozen.tsv","outputs/inputs.tsv","outputs/windows.tsv","outputs/grids.tsv",
            "outputs/implants.tsv","outputs/modern.tsv","outputs/modern_windows.tsv","outputs/sampling.tsv",
            "outputs/seeds.tsv","outputs/recurrence.tsv"]),
        (NETWORK, "Locked medieval replay 304da04", [
            "study.py","replay.py","audit.py","direct.py","checks.py","outputs/screen_lock.tsv",
            "outputs/replay_lock.tsv","outputs/people.tsv","outputs/check.tsv","outputs/requests.tsv",
            "outputs/audit.tsv","outputs/direct.tsv","outputs/updates.tsv"]),
        (NETWORK.parent/"07_incremental", "Incremental discovery 304da04", [
            "engine.py","discover.py","calibration.py","ledger.py","queue_checks.py"]),
        (ROOT/"acceleration/04_reuse", "Replay import support f0f301c", ["reuse.py","shared_run.py"]),
        (ROOT/"acceleration/01_pilot", "Public cache configuration", ["common.py"]),
        (HERE, "Single modern participant", ["DESIGN.md","run.sh","fileset.py","measurements.py","scan.py",
            "seed.py","survey.py","build.py","routes.py","focal.py","synthesis.py","provenance.py"])]:
        for name in names:
            p = base/name
            size, checksum = registered_metadata(p)
            yield dict(key=base.name+"/"+name, location="repo", source=original(p.relative_to(ROOT)),
                       accession=source, size_bytes=size, sha256=checksum)


if __name__ == "__main__":
    save(OUT/"inputs.tsv", inputs())
