"""Test the handoff in memory against the pinned collection. Never publish a release."""
import argparse
import json
from collections import Counter
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from sources import (current, HERE, OUT, FAMILY, COLLECTION, SNAPSHOT, TOOL, digest, keyed, lines,
                     objects, read, require, tsv)
from build import BOY, GIRL, MOTHER, MAN, WOMAN, counts

REGIONS = ("pacific", "mediterranean", "lake_sevan", "middle_east")
MAP = "context/merged/regional_lineages.jsonl"
FAMILIES = "context/merged/pedigrees.jsonl"


def pinned_python(repository, revision, folder, *paths):
    """Load only the Python sources used by this preview, even after a toolkit update."""
    def git(*args):
        return subprocess.check_output(["git", "-C", repository, *args])
    for name in git("ls-tree", "-r", "--name-only", revision, "--", *paths).decode().splitlines():
        if name.endswith(".py"):
            path = folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(git("show", revision + ":" + name))


def assemble(registry):
    """Run catalog checks with the proposed context rows. No files enter the registry."""
    import catalog
    folder = registry / "releases" / SNAPSHOT
    require(catalog.verify(folder) == SNAPSHOT, "Different snapshot")
    manifest = read(folder / "manifest.tsv")
    files = {name:(folder/name).read_bytes() for name in ["identities.tsv","regional_annotations.tsv",
             *(r["file"] for r in manifest)]}
    for row in read(OUT / "sources.tsv"):
        path = Path(row["path"])
        dest = row["file"]
        require(row["role"] == "context" and row["name"] == "jewish" and
                row["repository"] == "jewish-genetics" and dest.startswith("context/jewish/")
                and path.suffix == ".tsv" and dest not in files, dest)
        data = (HERE.parents[1] / current(path)).read_bytes()
        files[dest] = data
        # A dry run deliberately has no publication revision.
        manifest.append(dict(row, revision="preview", bytes=str(len(data)), sha256=digest(data)))
    files["manifest.tsv"] = tsv(manifest)
    trial = catalog.assemble(files)
    for name in ("merged.jsonl", "membership.tsv", "counts.tsv", MAP, FAMILIES):
        require(trial[name] == (folder/name).read_bytes(), "Context changed " + name)
    for name in ("people.tsv","relationships.tsv","pedigrees.jsonl","exploratory.jsonl",
                 "reviews.tsv","intersection.tsv","inputs.tsv"):
        require(files["context/jewish/"+name] == (FAMILY/name).read_bytes(), name)
    return trial


def mapping(files, panel, merged):
    rows = objects(files[MAP])
    members = keyed(list_csv(files["membership.tsv"]), "id")
    ids = keyed(list_csv(files["identities.tsv"]), "id")
    people = keyed(read(FAMILY/"people.tsv"), "id")
    require(people.keys() == panel.people.keys() ==
            {w for w,r in members.items() if "jewish" in r["panels"].split(",")}, "Membership")
    shared = {w for w in people if len(merged.people[w]["networks"]) > 1}
    require(shared == ids.keys() and len(shared) == 5, "Review shared identities")
    for w, p in people.items():
        profile = merged.people[w]
        require(profile["master_id"] == p["master_id"] and
                all(profile[k] == panel.people[w][k] == p[k] for k in ("site","date","mean_ce","assay")),
                "Unmatched " + w)
        if w in shared:
            require(ids[w]["networks"].split(",") == profile["networks"] and
                    all(ids[w][k] == p[k] for k in ("master_id","skeletal_code","site","assay","mean_ce")),
                    "Shared identity " + w)
    rows.append(dict(kind="mapping", network="jewish", source_release=panel.digest,
                     target_release=merged.digest, people={w:w for w in people},
                     source="membership.tsv", source_sha256=digest(files["membership.tsv"])))
    return rows, shared


def list_csv(data):
    import csv
    import io
    return list(csv.DictReader(io.StringIO(data.decode(), newline=""), delimiter="\t", strict=True))


def companions(files):
    """Reconstruct both files using the catalog tables alone."""
    base = "context/jewish/"
    calls = list_csv(files[base+"lineage_observations.tsv"])
    for row in calls:
        row["flags"] = json.loads(row["flags"])
        for key in ("branch","tree","version"):
            if row[key] == "..":
                row[key] = None
    for binding in list_csv(files[base+"lineage_bindings.tsv"]):
        panel = files[binding["panel"]]
        family = files[base+binding["family"]]
        require(digest(panel) == binding["release"] and digest(family) == binding["family_sha256"],
                "Unreviewed panel or family evidence")
        data = lines([dict(kind="lineages",schema=1,release=binding["release"]), *calls])
        require(digest(data) == binding["lineage_sha256"] and
                data == (OUT/binding["lineages"]).read_bytes(), binding["lineages"])
        yield panel, data, family


def reject(action, reason):
    try:
        action()
    except ValueError as error:
        require(reason in str(error), str(error))
        return
    raise ValueError("Accepted invalid input: " + reason)


def test_queries(panel, calls, records, sources=None):
    from genetic_network.lineages import report
    args = dict(records=records, sources=sources)
    trio = report(panel, calls, trio=(BOY,MOTHER,GIRL), **args)
    require({r["model"] for r in trio["models"][0] if r["status"] == "open"} ==
            {"branches_1_1","parent_siblings"}, "Erfurt family alternatives")
    require(Counter(r["kind"] for r in trio["context"][0]) == {"arm":3,"link":6}, "Family evidence")
    mt = [r for r in trio["comparisons"][0] if r["system"] == "mt"]
    require(len(mt) == 3 and all(r["same_label"] and r["finding"] == "unresolved"
            and r["branch_a"] == "U1b1" for r in mt), "Warnings on known maternal lines")
    hidden = report(panel, calls, start=BOY, hide=[(BOY,MOTHER)], **args)
    require(all(r["b"] != MOTHER for r in hidden["comparisons"][0]) and
            all(MOTHER not in (r["a"],r["b"]) for r in hidden["context"][0]), "Hidden mother")
    y = report(panel, calls, start=BOY, system="Y", **args)
    pair, = [r for r in y["comparisons"][0] if r["b"] == MAN]
    require(pair["finding"] == "unresolved" and not y["groups"][0], "Flagged Y comparison")
    woman = report(panel, calls, start=WOMAN, system="mt", **args)
    group, = woman["groups"][0]
    require(group["shared"] == "K1a1b1a" and
            {"I13866.AG","I14741.AG.TW","I14903.AG"} <= set(json.loads(group["members"])),
            "Unflagged mitochondrial search")
    require(not any(BOY in (r["a"],r["b"]) or MAN in (r["a"],r["b"])
                    for r in woman["context"][0] if r["kind"] != "entry"), "Unreviewed route")
    return group["count"]


def exhaustive(panel, calls, records, sources, evidence):
    """Compare actual grouped results to an independent direct label lookup for every start."""
    from genetic_network.lineages import report
    labels = {}
    for r in evidence.observations.values():
        if r["branch"] and not r["flags"]:
            labels.setdefault((r["system"],r["branch"]),set()).add(r["person"])
    for w in sorted(panel.people):
        result = report(panel, calls, sources=sources, records=records, start=w)
        expected = {(s,v,b) for (s,v),group in labels.items() if w in group for b in group
                    if w != b and tuple(sorted((w,b))) not in evidence.holds}
        actual = {(r["system"],r["shared"],b) for r in result["groups"][0]
                  for b in json.loads(r["members"])}
        require(actual == expected and not result["replicates"][0], w)
    print("Replayed every start in the", len(panel.people), "person panel.")


def replay(tool, registry, full=False):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        pinned_python(tool, TOOL, folder, "genetic_network")
        pinned_python(registry, COLLECTION, folder, "catalog.py", "regional_lineages.py",
                      "regional_sources.py", "schema_v1.py")
        sys.path.insert(0, tmp)
        try:
            return compare_preview(registry, full)
        finally:
            sys.path.remove(tmp)


def compare_preview(registry, full):
    from genetic_network.lineages.evidence import Evidence
    from genetic_network.lineages.search import comparisons
    from genetic_network.model import Panel
    from genetic_network.pedigrees.search import Layer

    files = assemble(registry)
    contacts = read(OUT/"connections.tsv")
    panels = []
    for idx,(data, lineage, family) in enumerate(companions(files)):
        panel = Panel(objects(data))
        calls = objects(lineage)
        records = objects(family)
        evidence = Evidence(panel,calls)
        layer = Layer(panel,records)
        prefix = ("main","exploratory")[idx]
        registered = {(r["a"],r["b"]) for r in contacts if r[prefix+"_contact"] == "1"}
        require(layer.links.keys() | layer.evidence.keys() == registered and
                len(layer.births) == 28 and len(layer.evidence) == 57 and
                len(panel.candidates) == 912 and len(panel.entries) == 1566 and not panel.reserved,
                "Existing contacts or requests")
        pairs = [(r["a"],r["b"]) for r in contacts]
        _, findings, replicates = comparisons(evidence, panel.people, pairs, ("mt","Y"), False, layer)
        require(not replicates and all(findings[r["a"],r["b"],s] == r[s]
                                       for r in contacts for s in ("mt","Y")), "Pair comparison")
        test_queries(panel,calls,records)
        panels.append((panel,calls,records,evidence))
        if full and not idx:
            exhaustive(panel,calls,records,None,evidence)
    panel, calls, records, original = panels[0]
    reject(lambda: Evidence(panels[1][0],calls), "Different lineage release")
    merged = Panel(objects(files["merged.jsonl"]))
    mapping_rows, shared = mapping(files,panel,merged)
    sources = {n:(Panel(objects(files[n+".jsonl"])),objects(files[f"context/{n}/lineages.jsonl"]))
               for n in REGIONS}
    before = Evidence(merged, mapping_rows[:-1], sources)
    sources["jewish"] = (panel,calls)
    merged_calls = Evidence(merged, mapping_rows, sources)
    duplicate = before.observations.keys() & original.observations.keys()
    require({original.observations[k]["person"] for k in duplicate} == shared and
            all(len(v) == (2 if k in duplicate else 1) for k,v in merged_calls.origins.items())
            and merged_calls.observations == {**before.observations, **original.observations}
            and all(len(keys)==1 for keys in merged_calls.calls.values())
            and {w for w,s in merged_calls.calls} == merged.people.keys(), "Repeated shared observations")
    require(before.holds == merged_calls.holds == {("IRN23.TW","IRN25.TW")}, "Regional hold")
    from genetic_network.lineages import report
    held = report(merged, mapping_rows, sources=sources, start="IRN23.TW")
    require(not any(r["b"] == "IRN25.TW" for r in held["comparisons"][0]), "Hold without family file")
    bad = [dict(r,branch="test") if r.get("person") == "QED-7.SG" else r for r in calls]
    reject(lambda: Evidence(merged, mapping_rows, dict(sources,jewish=(panel,bad))), "Conflicting reuse")
    union_records = objects(files[FAMILIES])
    require([dict(r, release=merged.digest, source="jewish/"+r["source"]) for r in records] ==
            [r for r in union_records if r["source"].startswith("jewish/")], "Merged family records")
    n = test_queries(merged,mapping_rows,union_records,sources)
    if full:
        exhaustive(merged,mapping_rows,union_records,sources,merged_calls)
    summary = []
    for name,layer in (("regional",before),("jewish",original),("combined",merged_calls)):
        row = counts(name,list(layer.observations.values()))
        row.update(held_pairs=len(layer.holds), distinct_records=len(layer.observations),
                   exports=sum(len(v) for v in layer.origins.values()))
        summary.append(row)
    print("Verified the five-source preview,",len(duplicate),"duplicate exports and",n,
          "other people with the unflagged grave 45 mt label.")
    return {"preview.jsonl":lines(mapping_rows), "preview_counts.tsv":tsv(summary)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, required=True)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--all", action="store_true", help="replay all Jewish and combined starts")
    parser.add_argument("--save", action="store_true", help="write the two local preview artifacts")
    args = parser.parse_args()
    for name,data in replay(args.tool,args.registry,args.all).items():
        if args.save:
            (OUT/name).write_bytes(data)
        else:
            require((OUT/name).read_bytes() == data, "Changed preview " + name)
