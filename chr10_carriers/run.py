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
    ap.add_argument("--bcf", type=Path)
    ap.add_argument("--ref", type=Path)
    ap.add_argument("--reference-only", action="store_true")
    ap.add_argument("--stage", choices=["audit", "validation", "all"], default="all")
    opt = ap.parse_args()
    out = opt.repo / opt.output
    out.mkdir(exist_ok=True, parents=True)
    if bool(opt.bcf) != bool(opt.ref) or (opt.reference_only and not opt.ref):
        ap.error("Supply both --bcf and --ref for the secondary checks")
    facts = manifest(opt.repo, opt.panel, opt.snp, opt.h5, opt.bcf, opt.ref)
    write(out, "inputs", facts)
    people = roster(opt.repo)
    digest = next(r["sha256"] for r in facts if r["input_id"] == SNP)
    region = Region(opt.h5, opt.snp, opt.panel, people, digest)
    region.audit(opt.repo, out, people)
    if opt.reference_only:
        from controls import comparisons
        from matching import membership
        comparisons(region, opt.ref, people, membership(opt.repo, len(people)), out)
        return
    if opt.stage != "audit":
        from screen import search
        search(opt.repo, out, region, people, opt.stage == "all")
    if opt.ref and opt.stage == "all":
        from supplement import check_extra
        from controls import comparisons
        from matching import membership
        check_extra(opt, out, people, region, digest)
        comparisons(region, opt.ref, people, membership(opt.repo, len(people)), out)


if __name__ == "__main__":
    main()
