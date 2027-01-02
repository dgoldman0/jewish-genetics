"""Check prior measurements and catalog membership independently of allele scoring."""

import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
from common import BUNDLE, COLLECTION, REL, read, record, write
from genetic_network.intervals import IntervalRelease
from pattern_atlas import AtlasStore, __version__

from prepare import OUT, WORK, N

MANIFEST = "fd031e7bc1c416fba612071a060f975095002a2dfe4db0067aabb4101e44d60f"
PINS = {
    "population.json": "d92edff4ee544405bfd23d4d093a49962919b8a7a9417fdf3131b448d7f935c7",
    "seal.json": "4303341a9cd787e900ffa0581e202935a4d694ad847a844751553f8a138205ad",
    "store/manifest.json": MANIFEST,
}


def main():
    archive = Path(os.environ["ARCHIVE"])
    bundle = Path(os.environ["PANEL"])
    assert __version__ == "0.1.1rc2" and bundle.name == BUNDLE
    print("Catalog reader", __version__, flush=True)
    extra = []
    for key, value in PINS.items():
        item = record(archive / key, "pattern_atlas/" + key)
        assert item["sha256"] == value
        extra.append(item)
    meta = json.loads((archive / "store/manifest.json").read_text())["metadata"]
    assert (
        meta["source_collection"] == COLLECTION
        and meta["local_population"]["merge_manifest.tsv"] == BUNDLE
    )
    lib = IntervalRelease(REL, collection=COLLECTION)
    assert meta["source_release"] == lib.registry.release
    orig = read(bundle / "panel.tsv")
    index, selection = lib.screen(
        orig, reviews=("none", "pass", "lineage_unknown", "damage_unknown")
    )
    rows = read(WORK / "people.tsv")
    active = {r["id"] for r in rows if r["source"] == "registry"}
    assert active == {orig[i]["genetic_id"] for i in selection.indices}
    target = {
        r["id"]
        for r in read(OUT / "candidates.tsv")
        if r["positive"] == "1" and r["template"] == "combined"
    }
    original = {r["id"] for r in rows if r["status"] == "original"}
    spans = []
    for m in lib.measured(active):
        s = m.link.span
        if s.chrom != 4 or s.end_bp < N[0] or s.start_bp > N[1]:
            continue
        pair = {m.link.a, m.link.b}
        spans.append(
            dict(
                a=m.link.a,
                b=m.link.b,
                map=m.map_id,
                source=m.network,
                start=s.start_bp,
                end=s.end_bp,
                status=m.status,
                reviewed=int(pair.issubset(index)),
                original=len(pair & original),
                candidate=len(pair & target),
            )
        )
    write(
        OUT / "registry_intervals.tsv",
        sorted(spans, key=lambda r: (r["a"], r["b"], r["start"], r["end"])),
        ["a", "b", "map", "source", "start", "end", "status", "reviewed", "original", "candidate"],
    )
    # Preserve only physical comparisons with the original region across maps.
    print("Registry intervals", len(spans), flush=True)
    catalogs = []
    links = defaultdict(set)
    studies = {x["master"] for x in rows if x["id"] in target}
    used = {x["master"] for x in rows if x["id"] in original}
    store = AtlasStore.load(archive / "store", verify_digests=True, load_profiles=False)
    store.validate()
    for inc in store.incidences:
        if inc.supported:
            links[inc.vertex_id].add(inc.person_id)
    positions = []
    with (bundle / "markers.snp").open() as f:
        for line in f:
            _, c, cm, bp, *_ = line.split()
            if c == "4" and N[0] <= int(bp) <= N[1]:
                positions.append(100 * float(cm))
    d = dict(np.load(WORK / "interval.npz"))
    cm = d["cm"][(d["bp"] >= N[0]) & (d["bp"] <= N[1])]
    for name, axis in [("grch37_1240k_std", positions), ("grch37_jewish_imputed", cm)]:
        lo, hi = float(min(axis)), float(max(axis))
        print(name, lo, hi)
        for v in store.find_vertices(
            chrom=4, start_cm=lo, end_cm=hi, builder="ibd_clade", source_map=name
        ):
            both = links[v.vertex_id]
            catalogs.append(
                dict(
                    map=name,
                    vertex=v.vertex_id,
                    lo=round(lo, 6),
                    hi=round(hi, 6),
                    start=v.start_cm,
                    end=v.end_cm,
                    competing=len(store.competing_vertices(v.vertex_id)),
                    support=len(both),
                    original=",".join(sorted(both & used)) or "none",
                    candidate=",".join(sorted(both & studies)) or "none",
                    review=v.metadata.get("max_review_tier", "unknown"),
                )
            )
    write(
        OUT / "atlas.tsv",
        catalogs,
        [
            "map",
            "vertex",
            "lo",
            "hi",
            "start",
            "end",
            "competing",
            "support",
            "original",
            "candidate",
            "review",
        ],
    )
    print(
        "Catalog",
        len(catalogs),
        "original",
        sum(r["original"] != "none" for r in catalogs),
        "candidate",
        sum(r["candidate"] != "none" for r in catalogs),
    )
    items = read(WORK / "base.tsv") + extra
    write(OUT / "inputs.tsv", items)


if __name__ == "__main__":
    main()
