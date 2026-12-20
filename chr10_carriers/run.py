"""Reconstruct, validate by person and screen the archived survey."""
import argparse
from pathlib import Path

from registry import SNP, manifest, roster, write
from reconstruct import Region


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("panel", "snp", "h5", "repo"):
        ap.add_argument(arg, type=Path)
    ap.add_argument("--output", default="outputs", type=Path)
    ap.add_argument("--stage", choices=["audit", "validation", "all"], default="all")
    opt = ap.parse_args()
    out = opt.repo / opt.output
    out.mkdir(exist_ok=True, parents=True)
    facts = manifest(opt.repo, opt.panel, opt.snp, opt.h5)
    write(out, "inputs", facts)
    people = roster(opt.repo)
    digest = next(r["sha256"] for r in facts if r["input_id"] == SNP)
    region = Region(opt.h5, opt.snp, opt.panel, people, digest)
    region.audit(opt.repo, out, people)
    if opt.stage != "audit":
        from screen import search
        search(opt.repo, out, region, people, opt.stage == "all")


if __name__ == "__main__":
    main()
