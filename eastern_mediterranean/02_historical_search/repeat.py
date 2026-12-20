"""Re-examine previously stable intervals in larger panels when still unmeasured."""
from direct import direct
from compute import HERE, OUT, read, save, check, sha
from tabulate import FITS, by_pair

PLAN = "1ec08666da0bd4cc464b9263c5d769416768a1a3"
DIGEST = "265cfa1d64cf938f31377a2dc0cf3d3e41a5225a5984706cb8a0331e4c712ab0"


if __name__ == "__main__":
    design = HERE/"REPEAT.md"
    check(sha(design) == DIGEST, "Panel repeat plan")
    prior = set()
    for fit in FITS:
        if prior:
            direct(fit, prior)
        for folder in ("", "nested/extra", "direct"):
            prior.update(k for k, row in by_pair(read(OUT/fit/folder/"pairs.tsv")).items()
                         if row["evidence"] == "stable")
    manifest = [r for r in read(OUT/"inputs.tsv") if r["revision"] != PLAN]
    manifest.append(dict(repository="jewish-genetics", revision=PLAN,
                         file="eastern_mediterranean/02_historical_search/REPEAT.md",
                         accession="design", size_bytes=design.stat().st_size, sha256=DIGEST))
    save(OUT/"inputs.tsv", manifest)
