"""Start a one-step discovery scan at one or more dated public records."""
import argparse
from pathlib import Path
import tempfile

from records import HERE, OUT, Registry, inputs, read, require, save


def parse(values):
    starts = {}
    for spec in values:
        name, _, text = spec.partition(":")
        require(name and name not in starts, "duplicate or empty start")
        starts[name] = {int(c) for c in text.split(",")} if text else set()
    require(len({bool(v) for v in starts.values()}) == 1,
            "use a masked chromosome for each start or no mask throughout")
    return starts


def edges(scored):
    """One record per screen-positive comparison. No transitive inference."""
    by = {}
    for r in scored:
        by.setdefault((r["start"], r["other"]), {})[r["panel"]] = r
    links = []
    for (a, b), fits in sorted(by.items()):
        row = next(iter(fits.values()))
        modes = {k: fits[k]["support"] if k in fits else "unfitted" for k in ("full", "held")}
        if not ({"segment", "score"} & set(modes.values())):
            continue
        links.append(dict(start=a, other=b, earlier_mean=int(float(row["years"]) > 0),
                          years=row["years"], geography=row["geo"], km=row["km"], scope=row["scope"],
                          annotated=row["annotated"], full=modes["full"], held=modes["held"],
                          full_flags=fits["full"]["flags"] if "full" in fits else "unfitted",
                          held_flags=fits["held"]["flags"] if "held" in fits else "unfitted"))
    return links


def export(reg, meta, full, masked, scored, out):
    from prediction import exposures
    ledger = exposures(reg, meta, full, masked, scored)
    if not any(reg.chroms.values()):
        ledger = [{k: v for k, v in row.items() if not k.startswith("held_")} for row in ledger]
    save(out, "exposure", ledger)
    names = sorted({k for r in scored for k in (r["start"], r["other"])} | reg.starts)
    save(out, "people", [reg.people[k] for k in names])
    links = edges(scored)
    save(out, "links", links, None if links else ["start", "other", "full", "held"])


def run(starts, cache=None):
    tables, _ = inputs(dated=True)
    reg = Registry(tables, starts)
    print(len(reg.starts), "dated starts,", len(reg.pairs), "possible same-date or earlier comparisons")
    if cache is None or not reg.pairs:
        return
    from discovery import main
    work = HERE/"work"
    work.mkdir(exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="dated_", dir=work))
    out = folder/"outputs"
    out.mkdir()
    print(folder, flush=True)
    save(out, "inputs", [r for r in read(OUT/"inputs.tsv") if r["key"] != "focal_paths"])
    save(out, "starts", [dict(start=k, mean_ce=reg.people[k]["mean_ce"],
                              full_date=reg.people[k]["full_date"],
                              omitted=",".join(map(str, sorted(starts[k]))) or "none")
                         for k in sorted(reg.starts)])
    main(cache, out, starts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", action="append", required=True, help="ID or ID:chromosome,chromosome")
    parser.add_argument("--cache", type=Path, help="Score using the public cache. Omit to count pairs only.")
    args = parser.parse_args()
    run(parse(args.start), args.cache)
