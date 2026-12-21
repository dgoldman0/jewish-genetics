"""Build the two public lineage companions and portable registry inputs."""
import argparse
import json
from collections import Counter
from sources import (original, OUT, HERE, ROOT, BASE, COLLECTION, SNAPSHOT, FAMILY, ERFURT,
                     SEARCH, PUBLICATION, HISTORY, SEGMENTS, AADR, SUPP, ARCHIVE, TARREGA,
                     Path, read, keyed, tsv, require, digest, lines, objects, extract)

BOY, MOTHER, GIRL = "I14853.AG", "I14850.AG", "I14898.AG"
WOMAN, MAN = "I13867.AG", "I13865.AG"
EXTRACT = "6c82350ff253145fb790179aa76080df71665d3d4663898d61d34e9a10992298"
INPUTS = [FAMILY / name for name in ("people.tsv", "relationships.tsv", "measurements.tsv",
          "pedigrees.jsonl", "exploratory.jsonl", "inputs.tsv")] + [
    HISTORY, SEGMENTS, PUBLICATION / "inputs.tsv", PUBLICATION / "tarrega_mass_grave_stratification.tsv",
    ROOT / "modern_placement/04_backward/outputs/quality.tsv", ROOT / "historical_network/05_discovery/outputs/duplicates.tsv",
    SEARCH / "boundary_pairs.tsv", SEARCH / "prior.tsv", SEARCH / "captures.tsv",
    ERFURT / "people.tsv", ERFURT / "intervals.tsv", ERFURT / "direct.tsv",
    ERFURT / "assessment.tsv", ERFURT / "paired_reads.tsv"]
# Only tables are additive context in this version of the portable catalog.
TABLES = {"annotations.tsv":"lineage_annotations.tsv", "inputs.tsv":"lineage_inputs.tsv",
          "observations.tsv":"lineage_observations.tsv",
          "bindings.tsv":"lineage_bindings.tsv", "counts.tsv":"lineage_counts.tsv",
          "connections.tsv":"lineage_connections.tsv", "erfurt_reviews.tsv":"erfurt_reviews.tsv",
          "erfurt_labels.tsv":"erfurt_labels.tsv", "erfurt_overlap.tsv":"erfurt_overlap.tsv"}


def inventory():
    rows = [dict(input_id=k, public_source_accession=name, size_bytes=size, sha256=h)
            for k, (name, size, h) in ARCHIVE.items()]
    rows.append(dict(input_id=f"releases/{SNAPSHOT}/checksums.tsv",
                     public_source_accession="genetic-networks " + COLLECTION,
                     size_bytes=6460, sha256=SNAPSHOT))
    for p in INPUTS:
        data = p.read_bytes()
        rows.append(dict(input_id=original(p.relative_to(ROOT)),
                         public_source_accession="jewish-genetics " + BASE,
                         size_bytes=len(data), sha256=digest(data)))
    for r in read(FAMILY / "inputs.tsv"):
        if r["repository"] == "genetic-network-discovery" and r["file"].endswith(".jsonl"):
            rows.append(dict(input_id=r["file"], public_source_accession=r["repository"] + " " + r["revision"],
                             size_bytes=r["bytes"], sha256=r["sha256"]))
    return rows


def reconcile(annotations):
    people = keyed(read(FAMILY / "people.tsv"), "id")
    history = keyed(read(HISTORY), "genetic_id")
    quality = keyed(read(ROOT / "modern_placement/04_backward/outputs/quality.tsv"), "id")
    pub = keyed(read(PUBLICATION / "tarrega_mass_grave_stratification.tsv"), "roq_id")
    source = keyed(read(PUBLICATION / "inputs.tsv"), "input_id")[SUPP]
    require(source["sha256"] == ARCHIVE[SUPP][2], SUPP)
    require(len(keyed(people.values(), "master_id")) == 379 and people.keys() == annotations.keys(),
            "Historical membership")
    require(not any(r["second"] in people for r in read(ROOT / "historical_network/05_discovery/outputs/duplicates.tsv")),
            "Review a secondary assay")
    for who, p in people.items():
        r, h, q = annotations[who], history[who], quality[who]
        require(p["build"] == q["build"] == "GRCh37" and q["exclude"] == "none" and
                q["release"].lower() == r["assessment"].lower() == "pass", who)
        require(r["master_id"] == h["master_id"] == p["master_id"] and
                r["sex"] == h["sex"] and {"M":"M", "F":"F", "U":"?"}[r["sex"]] == p["sex"]
                and r["assay"] == h["data_type"] == p["assay"] and
                all(p[k] == h[v] for k, v in (("date","full_date"), ("mean_ce","date_ce"),
                    ("site","locality"), ("skeletal_code","skeletal_code"))) and
                all(p[k] == q[k] for k in ("damage","mt","x","hapcon","review","warning","assay")),
                "Identity or quality " + who)
        require(r["mt"] == h["mt_haplo"] and r["warnings"] == p["warning"], who + " mt or warning")
        if who in TARREGA:
            s = pub[who]
            require(r["input_id"] == SUPP and p["source"] == "PRJEB107193" and
                    s["sequenced_clean"] == "True" and s["genetic_sex"] == r["sex"] and
                    s["arch_code"] == p["skeletal_code"] and s["mtdna_haplogroup"] == r["mt"] and
                    s["ydna_haplogroup"] == h["y_haplo"] == (r["y"] if r["sex"] == "M" else ""),
                    who + " supplement")
        else:
            require(r["input_id"] == AADR and r["y"] == h["y_haplo"], who + " Y")
    return people


def observations(rows):
    """Same IDs, uncertainty and metadata as regional_lineages.observations for shared assays."""
    for who, r in sorted(rows.items()):
        source = r["input_id"]
        archive = source == AADR
        accession, _, sha = ARCHIVE[source]
        for system in ("mt", "Y"):
            y = system == "Y"
            if y and r["sex"] != "M":
                continue
            value = r[system.lower()]
            label = None if value in ("..", "n/a (<2x)") else value
            require(label is None or label.isprintable() and label[:1].isupper(), who + " code")
            flags = []
            if archive and r["warnings"] != "..":
                flags.append(r["warnings"])
            if y and r["y_manual"] != "..":
                flags.append("Review manual Y annotation " + r["y_manual"])
            if archive:
                title = accession + " " + AADR
                resolution = "automatic terminal notation" if y else "archive mtDNA label"
            else:
                title = accession + (" Table S10" if y else " Table S6")
                resolution = "published Yleaf label" if y else "published mtDNA label"
            yield dict(kind="observation", person=who, system=system, assay=r["assay"],
                       source=title, source_sha256=sha, id=f"{who}/{system}", method="archive",
                       branch=label, resolution=resolution, tree="YFull" if y and archive else None,
                       version="12.03" if y and archive else None,
                       support="reported" if label else "uncertain", flags=flags)


def counts(name, calls):
    reported = [r for r in calls if r["branch"]]
    clear = [r for r in reported if not r["flags"]]
    def people(rows):
        return len({r["person"] for r in rows})
    def n(rows, system):
        return sum(r["system"] == system for r in rows)
    return dict(panel=name, people=people(calls), any_reported=people(reported),
                y_reported=n(reported, "Y"), mt_reported=n(reported, "mt"),
                any_unflagged=people(clear), y_unflagged=n(clear, "Y"), mt_unflagged=n(clear, "mt"),
                missing_calls=len(calls)-len(reported), held_pairs=0)


def compare(calls, a, b, system):
    if (a, system) not in calls or (b, system) not in calls:
        return "missing"
    x, y = calls[a, system], calls[b, system]
    if x["flags"] or y["flags"] or not (x["branch"] and y["branch"]):
        return "unresolved"
    return "label_only" if x["branch"] == y["branch"] else "different_label"


def connections(calls, families):
    lookup = keyed(calls, "person", "system")
    arms = keyed([r for r in families if r["kind"] == "arm"], "a", "b")
    measures = read(FAMILY / "measurements.tsv")
    main = Counter(tuple(sorted((r["a"], r["b"]))) for r in measures if r["main"] == "1")
    alt = Counter(tuple(sorted((r["a"], r["b"]))) for r in measures)
    rows = []
    for r in read(FAMILY / "relationships.tsv"):
        a, b = k = r["a"], r["b"]
        require(a < b and [main[k], alt[k]] == [int(r[t+"_segments"]) for t in ("main","exploratory")],
                f"Intervals {k}")
        arm = arms.pop(k, None)
        if r["evidence"] in ("measured_only", "time_review"):
            require(arm is None, k)
        else:
            require(arm and all(arm[t] == r[t] for t in ("parent","source","evidence")), k)
        rows.append(dict(a=a, b=b, family=r["family"], parent=r["parent"], evidence=r["evidence"],
                         main_segments=main[k], exploratory_segments=alt[k], genome=r["genome"],
                         replicated=r["replicated"], main_contact=int(bool(arm or main[k])),
                         exploratory_contact=int(bool(arm or alt[k])),
                         Y=compare(lookup,a,b,"Y"), mt=compare(lookup,a,b,"mt")))
    require(not arms and alt.keys() <= keyed(rows,"a","b").keys(), "Unaccounted comparison")
    return rows


def labels(annotations):
    result = []
    for r in read(ERFURT / "people.tsv"):
        if r["panel"] != "1":
            continue
        a = annotations[r["id"]]
        require((a["y"], a["mt"], a["warnings"]) ==
                (r["terminal"], r["reported_mt"], r["warning"]), r["id"])
        result.append(dict(person=r["id"], grave=r["grave"], publication_Y=r["publication_Y"],
                           archive_Y=a["y"], publication_mt=r["publication_mt"], archive_mt=a["mt"],
                           assay=a["assay"], status="publication_context_only"))
    return result


def reviews():
    """One row per selected original interval. The overlap is a test within two of them."""
    prior = keyed(read(SEARCH / "prior.tsv"), "source")
    bounds = keyed(read(ERFURT / "intervals.tsv"), "region")
    direct = keyed(read(ERFURT / "direct.tsv"), "a","b","region","partition")
    pairs = keyed(read(SEARCH / "boundary_pairs.tsv"), "id","source","against","partition")
    alt, primary = read(SEARCH / "captures.tsv")
    require(alt["master"] == primary["master"] == "I14852" and
            alt["grave"] == primary["grave"] and alt["id"] == "I14852.AG" and
            primary["id"] == "I14852.AG.TW", "grave 41 alias")
    rows = []
    originals = read(SEGMENTS)
    for a, b, line, region, role in [
        (BOY, "I13863.AG.TW", 678, None, "measured"),
        (BOY, primary["id"], 525, None, "alternate_assay_review"),
        (BOY, WOMAN, 365, "boy_woman", "pair_review"),
        (WOMAN, MAN, 370, "man_woman", "pair_review"),
        (BOY, MAN, 1089, "old_1089", "failed_checks")]:
        s = originals[line-2]
        name = f"old_{line}"
        original_b = alt["id"] if line == 525 else b
        require({s["iid1"],s["iid2"]} == {a,original_b}, name)
        coords = [s[k] for k in ("ch","start_bp","end_bp","start_cm","end_cm")]
        def tests(who):
            return [pairs[who,name,a,t]["result"] for t in ("check","audit")]
        if region:
            v = bounds[region]
            require(coords == [v[k] for k in ("chrom","start_bp","end_bp","left_cm","right_cm")], name)
            results = [direct[a,b,region,t]["result"] for t in ("check","audit")]
            if line == 365:
                require(results == tests(b), "Repeated grave 45 checks")
        else:
            v = prior[name]
            require(coords == [v[k] for k in ("chrom","start_bp","end_bp","start_cm","end_cm")], name)
            results = tests(b)
        rows.append(dict(a=a, b=b, original_b=original_b, original_line=line, chrom=s["ch"],
                         start_bp=s["start_bp"], end_bp=s["end_bp"], start_cm=s["start_cm"],
                         end_cm=s["end_cm"], check=results[0], audit=results[1],
                         original_assay_checks="/".join(tests(original_b) if line == 525 else results),
                         status=role))
    return rows


def overlap():
    """Keep the three-person check with the reviewed pairs, outside the measured graph."""
    v = keyed(read(ERFURT / "intervals.tsv"), "region")["overlap"]
    reads = keyed([r for r in read(ERFURT / "paired_reads.tsv")
                   if r["chrom"] == v["chrom"] and r["min_templates"] == "1"], "markers", "strict")
    result = []
    for r in read(ERFURT / "assessment.tsv"):
        raw = reads[r["markers"], {"0.99":"0", "0.999":"1"}[r["gp"]]]
        require(raw["sites"] == r["opposed"] and r["continuous"] == "0", "Review overlap")
        result.append(dict(a=BOY, via=WOMAN, b=MAN, chrom=v["chrom"], start_bp=v["start_bp"],
                           end_bp=v["end_bp"], start_cm=v["left_cm"], end_cm=v["right_cm"],
                           **r, both_observed=raw["both"], opposing_reads=raw["opposed_supported"]))
    return result


def make():
    annotations = (OUT / "annotations.tsv").read_bytes()
    require(digest(annotations) == EXTRACT, "Review annotation extract")
    archive = keyed(read(OUT / "annotations.tsv"), "genetic_id")
    people = reconcile(archive)
    calls = list(observations(archive))
    result = {"inputs.tsv": tsv(inventory()), "erfurt_reviews.tsv": tsv(reviews()),
              "erfurt_overlap.tsv": tsv(overlap()),
              "erfurt_labels.tsv": tsv(labels(archive))}
    # The catalog accepts TSV context. Preserve the types needed to recreate JSON Lines.
    result["observations.tsv"] = tsv([{k: json.dumps(v, ensure_ascii=False) if k == "flags"
                                      else ".." if v is None else v for k,v in c.items()} for c in calls])
    result["counts.tsv"] = tsv([counts(name, [c for c in calls if condition(c["person"])])
                               for name,condition in [("jewish",lambda w: True),
                               ("erfurt",lambda w: people[w]["root"] == "1" and w not in TARREGA),
                               ("tarrega",lambda w: w in TARREGA),
                               ("comparison",lambda w: people[w]["root"] == "0")]])
    bindings = []
    for panel, family, filename in [("jewish.jsonl","pedigrees.jsonl","lineages.jsonl"),
                                   ("alternatives/jewish-exploratory.jsonl","exploratory.jsonl",
                                    "exploratory_lineages.jsonl")]:
        data = (FAMILY / family).read_bytes()
        records = objects(data)
        release, = {r["release"] for r in records}
        if family == "pedigrees.jsonl":
            main = records
            result["connections.tsv"] = tsv(connections(calls, main))
        else:
            require(records == [dict(r, release=release) for r in main], "Changed family records")
        result[filename] = lines([dict(kind="lineages", schema=1, release=release), *calls])
        bindings.append(dict(panel=panel, release=release, family=family, family_sha256=digest(data),
                             lineages=filename, lineage_sha256=digest(result[filename])))
    result["bindings.tsv"] = tsv(bindings)
    result["sources.tsv"] = tsv([dict(name="jewish", role="context", repository="jewish-genetics",
            path=original((OUT / name).relative_to(ROOT)), file="context/jewish/"+dest)
            for name,dest in TABLES.items()])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotation", type=Path)
    parser.add_argument("--supplement", type=Path)
    args = parser.parse_args()
    require(bool(args.annotation) == bool(args.supplement), "Supply both public sources")
    if args.annotation:
        fresh = extract(args.annotation, args.supplement)
        require(digest(fresh) == EXTRACT, "Different extraction")
        OUT.mkdir(exist_ok=True)
        (OUT / "annotations.tsv").write_bytes(fresh)
    for name,data in make().items():
        (OUT / name).write_bytes(data)
