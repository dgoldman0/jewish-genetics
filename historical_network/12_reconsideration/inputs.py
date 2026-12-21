"""Read only pinned, compact public tables. Keep the direct and imputed assays distinct."""
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
BASE = "bc1944bb882bf6b6ee2df635932052f98fbf85ef"
DESIGN = "3acaff4c53ff0f5769a7b6983ffb5bb7eb10a60c"
TOOL = "19d26cbef83d5f78c41d077c21509c993d71fb00"
REPLAY = "e0023a317cd165ab0ce781cb76e07283cd8b1724"
ARCHIVE = "tarrega_erfurt_kinship/03_diploid_imputation_ancibd/outputs/"
OLD = "modern_placement/06_replay/outputs/"
NEW = "modern_placement/11_calibration/outputs/"
ORDER = "applications/jewish/measurement/outputs/sequence.tsv"
PUBLIC = "AADR v66.p1 doi:10.7910/DVN/FFIDCW, PRJEB107193, PRJEB53475, PRJEB106907"
BUDGETS = (6, 12, 24)
GRAPHS = ("original", "uniform")
MODES = ["all_snps", "all_snps_cross_p0", "tv_only", "tv_only_cross_p0"]
METHODS = {m: dict(version="te32-"+BASE[:7], modes=MODES) for m in ("READv2", "KIN")}


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def git(repo, revision, path):
    return check_output(["git", "-C", str(repo), "show", revision+":"+path])


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def records(blob):
    return list(csv.DictReader(StringIO(blob.decode("utf8")), delimiter="\t"))


def read(file):
    return records(file.read_bytes())


def save(file, rows):
    rows = list(rows)
    with file.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def unique(rows, key):
    result = {}
    for r in rows:
        name = key(r)
        require(name not in result, f"Duplicate {name}")
        result[name] = r
    return result


class Sources:
    def __init__(self, tool):
        self.tool = tool
        self.inputs = []

    def blob(self, path, revision=BASE, accession=PUBLIC):
        other = revision in (REPLAY, TOOL)
        data = git(self.tool if other else HERE, revision, path)
        self.inputs.append(dict(repository="genetic-network-discovery" if other else "jewish-genetics",
                                file=path, revision=revision, accession=accession, size_bytes=len(data),
                                sha256=sha256(data).hexdigest()))
        return data

    def rows(self, path, revision=BASE):
        return records(self.blob(path, revision))

    def load_tool(self):
        # Import only the release committed before the rankings. Leave both checkouts untouched.
        self.temp = TemporaryDirectory()
        root = Path(self.temp.name)
        package = root/"genetic_network"
        package.mkdir()
        names = check_output(["git", "-C", str(self.tool), "ls-tree", "-r", "--name-only",
                              TOOL, "genetic_network"]).decode().splitlines()
        for name in names:
            if name.endswith(".py"):
                (root/name).write_bytes(self.blob(name, TOOL, "software"))
        sys.path.insert(0, str(root))
        import genetic_network
        require(Path(genetic_network.__file__).parent == package, "Unexpected tool import")

    def close(self):
        sys.path.remove(self.temp.name)
        self.temp.cleanup()


def landscape(src):
    from genetic_network.model import Link, Panel, number
    from genetic_network.reconsider import pair
    from genetic_network.review import FIELDS, tract
    require(src.blob("modern_placement/12_reconsideration/DESIGN.md", DESIGN, "design") ==
            (HERE/"DESIGN.md").read_bytes(), "Design changed")
    people = unique((r for r in src.rows(NEW+"people.tsv") if r["role"] == "medieval"),
                    lambda r: r["person"])
    original = unique((r for r in src.rows(OLD+"people.tsv") if r["panel"] == "medieval"),
                      lambda r: r["person"])
    ids = {k: r["direct"] for k, r in people.items()}
    require(len(people) == len(set(ids.values())) == len({k.split(".")[0] for k in ids}) == 26
            and people.keys() == original.keys() and sum(k != v for k, v in ids.items()) == 3,
            "Medieval identities")
    nodes = []
    for name, r in sorted(people.items()):
        old = original[name]
        columns = "direct idx site mean_ce build gp99 damage mt x hapcon gc review".split()
        check = {"full_date": "date", "assay": "direct_assay", "imputed_assay": "other_assay"}
        check.update({k: k for k in columns})
        require(all(r[k] and r[k] == old[v] for k, v in check.items()), name)
        require(r["build"] == "GRCh37" and r["eligible"] == "1" and r["release"].lower() == "pass"
                and number(r["gp99"]) >= number("0.65"), name)
        nodes.append(dict(kind="person", id=r["direct"], assay=r["assay"], source_id=name,
                          source_assay=r["imputed_assay"], date=r["full_date"], mean_ce=r["mean_ce"],
                          site=r["locality"], review=r["review"], root=False, reserved=False))
    universe = set(combinations(sorted(ids.values()), 2))
    scores = unique((r for r in src.rows(OLD+"direct.tsv") if r["retained"] == "100"
                     and {r["origin"], r["target"]} <= people.keys()),
                    lambda r: pair(ids[r["origin"]], ids[r["target"]]))
    require(scores.keys() == universe, "Full direct screening inventory")
    catalog = unique((x for x in src.rows(NEW+"catalog.tsv") if x["series"] == "medieval"
                      and x["hard"] == "0" and x["minimum"] == "12"), lambda x: x["ref"])
    partitions = [unique(src.rows(OLD+part+".tsv"), lambda x: "06/"+x["source_row"])
                  for part in ("check", "audit")]
    require(len(catalog) == 320 and all(d.keys() == catalog.keys() for d in partitions), "Tract inventory")
    accepted = {k: [] for k in GRAPHS}
    for ref, x in catalog.items():
        first, second = (d[ref] for d in partitions)
        for r in (first, second):
            require(pair(x["left"], x["right"]) == pair(r["a"], r["b"]) and
                    all(number(r[k]) == number(x[k]) for k in "chrom start_bp end_bp start_cm end_cm".split()),
                    ref)
        values = [int(x[k]) for k in ("chrom", "start_bp", "end_bp")] + [x["start_cm"], x["end_cm"]]
        counts = {name: {k: r[k] for k in FIELDS} for name, r in zip(("check", "audit"), (first, second))}
        span, a, b = tract(dict(segment=ref, span=values, **counts), "GRCh37")
        require((a, b) == (first["result"], second["result"]), ref)
        if a == b == "pass":
            link = Link(ids[x["left"]], ids[x["right"]], span, ref)
            accepted["original"].append(link)
            if x["clean"] == "1":
                accepted["uniform"].append(link)
    panels = {}
    for graph, links in accepted.items():
        expected = (122, 69) if graph == "original" else (95, 56)
        require((len(links), len({pair(e.a, e.b) for e in links})) == expected, graph)
        header = dict(kind="panel", schema=1, name="medieval-"+graph, build="GRCh37", min_cm="4")
        rows = [dict(kind="link", a=e.a, b=e.b, span=e.span.values(), ref=e.ref) for e in links]
        panels[graph] = Panel([header, *nodes, *rows])
    return panels, {k: number(r["score"]) for k, r in scores.items()}
