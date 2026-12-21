"""Compare screening rules and published community-level benchmarks."""
from collections import defaultdict
from io import BytesIO
from pathlib import Path
import re
import sys
from xml.etree import ElementTree
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
OUT = BASE/"outputs"
sys.path.insert(0, str(BASE.parent))
from records import Registry, digest, inputs, pair, read, require, save
from prediction import summarize
from backward import edges

MANIFEST = "921164f0f7a3dfae812c6989fa0237698dfaae589e14ec8af4f6fbdb73cf5347"
SITES = {"LEO098.AG": "LEO", "MGS292.AG": "MGS", "MGS001.AG": "MGS"}
CODES = {"KUP_EA": "Kunpeszér (early)", "LEO": "Leobersdorf", "KFJ": "Kunszállás",
         "MGS": "Mödling", "CSK": "Csokorgasse"}


def load(archive):
    require(digest(OUT/"inputs.tsv") == MANIFEST, "follow-up manifest")
    data = {}
    for r in read(OUT/"inputs.tsv"):
        if r["key"] == "Wang2025" and not archive:
            continue
        p = archive if r["key"] == "Wang2025" else BASE.parent/r["source"]
        require(p.stat().st_size == int(r["size_bytes"]) and digest(p) == r["sha256"], p)
        if p != archive:
            data[r["key"]] = read(p)
    return Registry(inputs()[0]), data


def diagnostics(data, out):
    save(out, "links", edges(data["audits"]))
    full = [r for r in data["audits"] if r["panel"] == "full"]
    subsets = {"all": full,
               "annotated_local": [r for r in full if r["annotated"] == "1" and r["geo"] == "local"],
               "annotated_cross": [r for r in full if r["annotated"] == "1" and r["geo"] == "cross"],
               "other_local": [r for r in full if r["annotated"] == "0" and r["geo"] == "local"],
               "other_cross": [r for r in full if r["annotated"] == "0" and r["geo"] == "cross"],
               "comparison": [r for r in full if r["control"] != "none"],
               "original": [r for r in full if r["original"] == "1"]}
    results = []
    for tag, group in subsets.items():
        # Every score-eligible pair was fitted by construction.
        tests = [r for r in group if float(r["all_z"]) >= 4.43 and float(r["tv_z"]) >= 2
                 and "damage" not in r["flags"]]
        for remove in (False, True):
            sym = [r for r in tests if remove or min(float(r["k1_"+k+"_gw_"+m])
                                                     for k in ("alt", "ref") for m in ("all", "tv")) > 0]
            def length(r):
                x, y, a, b, u, v = [float(r[k]) for k in ("ibd_cm_all", "ibd_cm_tv",
                                                         "llr_all", "llr_tv", "max_tract_all", "max_tract_tv")]
                return ((x >= 80 and y >= 25 and a >= 10 and b >= 3.5) or
                        (x >= 50 and u >= 20 and v >= 15 and a >= 8 and b >= 3.5) or
                        (x >= 25 and y >= 50 and a >= 5.5 and b >= 8))
            tracts = [r for r in sym if length(r)]
            selected = [r for r in tracts if min(float(r["tract_k1_"+k+"_all"]) for k in ("alt", "ref")) >= .15]
            if not remove:
                require(selected == [r for r in group if r["support"] == "segment"], tag)
            results.append(dict(group=tag, allele_check="omitted" if remove else "registered",
                                fits=len(group), both_scores=len(tests), genome_symmetry=len(sym),
                                tract_pattern=len(tracts), tract_symmetry=len(selected)))
    save(out, "filters", results)
    held = {pair(r["start"], r["other"]): r for r in data["audits"] if r["panel"] == "held"}
    by = defaultdict(list)
    for r in data["prediction"]:
        h = held[pair(r["start"], r["partner"])]
        by["annotated" if int(h["annotated"]) else "other"].append(r)
        by[r["start"]].append(r)
    rows = [dict(group=k, **s) for k in sorted(by) for s in summarize(by[k]) if s["omit_partner_site"] == "none"]
    save(out, "subsets", rows)
    summary = summarize(data["prediction"])
    decisions = []
    for target in ("start", "opposite"):
        original, *omissions = (r for r in summary if r["target"] == target)
        require(len(omissions) == original["sites"], "site omissions")
        tests = [original] + omissions
        passed = original["sites"] >= 3 and all(
            r[k] != "NA" and float(r[k]) > 0 for k in ("gain", "gain_tv") for r in tests)
        decisions.append(dict(target=target, starts=original["starts"], sites=original["sites"],
                              intervals=original["intervals"], gain=original["gain"],
                              gain_tv=original["gain_tv"],
                              min_omitted_gain=min(r["gain"] for r in omissions),
                              min_omitted_tv=min(r["gain_tv"] for r in omissions),
                              meets_prediction_rule=int(passed)))
    save(out, "decisions", decisions)


def worksheet(book, n):
    """Read selected cells without executing macros, hyperlinks or formulas."""
    shared = ["".join(elem.itertext()) for elem in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
    with book.open("xl/worksheets/sheet%d.xml" % n) as f:
        for _, row in ElementTree.iterparse(f):
            if not row.tag.endswith("}row"):
                continue
            cells = {}
            for c in row:
                v = c.findtext("{*}v")
                if c.get("t") == "s":
                    v = shared[int(v)]
                cells[c.get("r").rstrip("0123456789")] = v
            yield int(row.get("r")), cells
            row.clear()


def code(name):
    m = re.match(r"^((?:LEO|MGS)\d+)(?:[.]|$)", name)
    return m.group(1) if m else name


def counts_between(book):
    results = []
    for idx, cells in worksheet(book, 4):
        if idx == 3:
            require(cells["M"] == "npairs >20 cM" and cells["Q"] == "tot_comb", "aggregate columns")
        parts = (cells.get("A") or "").split("<-->")
        if len(parts) != 2 or set(parts) not in [
                {"LEO", "KFJ"}, {"LEO", "KUP_EA"}, {"MGS", "CSK"}, {"KFJ", "KUP_EA"}]:
            continue
        x, n = (float(cells[k]) for k in ("M", "Q"))
        require(int(x) == x and int(n) == n and 0 <= x <= n, "pair counts")
        results.append(dict(row=idx, site1=CODES[parts[0]], site2=CODES[parts[1]],
                            over20=int(x), possible=int(n)))
    require(len(results) == 4, "site comparisons")
    return results


def published(reg, data, archive, out):
    fits = {(r["start"], r["other"]): r["support"] for r in data["audits"] if r["panel"] == "full"}
    index = {}
    for a, b in reg.pairs:
        if a in SITES and reg.people[a]["site"] == reg.people[b]["site"]:
            k = pair(code(a), code(b))
            require(k not in index, k)
            index[k] = dict(start=a, other=b, site=SITES[a], annotated=int(pair(a, b) in reg.known),
                            fit=fits.get((a, b), "unfitted"), ibd_row="NA", over20="NA",
                            relatedness_row="NA", kin="NA", breadr="NA")
    with ZipFile(archive) as src:
        for table, name in [(3, "TableS3_IBDs_2024Oct6.xlsx"), (4, "TableS4_KInBREADR_revision_2024Oct6.xlsx")]:
            with ZipFile(BytesIO(src.read(name))) as book:
                if table == 3:
                    save(out, "between", counts_between(book))
                for sheet, header in [(1, 5), (2, 3)]:
                    for num, row in worksheet(book, sheet):
                        if num < header:
                            continue
                        if num == header:
                            require(row["A"] == ("iid1" if table == 3 else "pair"), (name, sheet))
                            require(row["K"] in ("n_IBD>20", "n_IBD.20") if table == 3 else
                                    row["B"].lower() == "kin_1st" and row["E"] == "BREADR_Est", "column labels")
                            continue
                        if not row.get("A"):
                            continue
                        cells = [row["A"], row["B"]] if table == 3 else row["A"].split("_")
                        if len(cells) != 2:
                            continue
                        k = pair(*map(code, cells))
                        if k not in index:
                            continue
                        result = index[k]
                        if table == 3:
                            require(result["ibd_row"] == "NA", k)
                            n = float(row["K"])
                            require(n >= 0 and n.is_integer(), n)
                            result.update(ibd_row=num, over20=int(n))
                        else:
                            require(result["relatedness_row"] == "NA", k)
                            result.update(relatedness_row=num, kin=row["B"] or "NA", breadr=row["E"] or "NA")
    save(out, "published", list(index.values()))

def benchmark(entries, out):
    stats = []
    for site in ("LEO", "MGS"):
        for group in ("all", "annotated", "other"):
            for category, kinds in [("segment", {"segment"}), ("other_fit", {"score", "none"}),
                                    ("unfitted", {"unfitted"})]:
                selected = [r for r in entries if r["site"] == site and r["fit"] in kinds and
                            (group == "all" or (int(r["annotated"]) == 1) == (group == "annotated"))]
                if not selected:
                    continue
                def values(key):
                    return [r[key] for r in selected if r[key] != "NA"]
                ibd, kin, breadr = [values(k) for k in ("over20", "kin", "breadr")]
                require(set(kin) <= {"un", "sec", "pc", "deg3", "sib"} and
                        set(breadr) <= {"First_Degree", "Second_Degree", "Unrelated"}, "estimates")
                stats.append(dict(site=CODES[site], group=group, screen=category, pairs=len(selected),
                                  ibd_rows=len(ibd), any_over20=sum(int(x)>0 for x in ibd),
                                  kin_rows=len(kin), kin_related=sum(x != "un" for x in kin),
                                  breadr_rows=len(breadr), breadr_related=sum(x != "Unrelated" for x in breadr)))
    save(out, "benchmark", stats)


def run(out=OUT, archive=None):
    reg, data = load(archive)
    diagnostics(data, out)
    if archive:
        published(reg, data, archive, out)
    entries = read((out if archive else OUT)/"published.tsv")
    require(len(entries) == len({(r["start"], r["other"]) for r in entries}) == 933, "within-site panel")
    benchmark(entries, out)


if __name__ == "__main__":
    import argparse
    import tempfile
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)
            run(out, args.archive)
            files = list(out.glob("*.tsv"))
            require(len(files) == (7 if args.archive else 5), "follow-up output count")
            for p in files:
                require(p.read_bytes() == (OUT/p.name).read_bytes(), p.name)
            print(len(files), "follow-up tables match")
    else:
        run(OUT, args.archive)
