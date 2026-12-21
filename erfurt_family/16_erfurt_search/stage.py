"""Stage the frozen text sources. Keep the public genotype files in the compute cache."""
import csv
import hashlib
import io
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
REF = HERE / "work/refs"
BASE = "b88c9b9402e8e7df2571ad6f99f9a3d540d19dc1"
PAC = "b635c50dd701cfe0c7a046ebed950dd675471ff4"
RELEASE = "e4fd8a025aab71c722ca1e58b4da6250d72f65a3494a14ef84dd7a6750ca1045"
PANEL = "bb4f2ccfce4f104d003531f1873fd51fb2088df532085c6f7f5bf5cf5f60a378"
SON, MOM, SIS, GRAVE = "I14853.AG", "I14850.AG", "I14898.AG", "I13863.AG.TW"
FAMILY = (SON, MOM, SIS)
MODES = ("direct", "imputed", "Behar", "Bray")


def design_sha():
    """Check the registered wording with the relative links it had at registration."""
    text = (HERE / "DESIGN.md").read_bytes()
    text = text.replace(b'](../../modern_placement/04_backward/DESIGN.md)',
                        b'](../04_backward/DESIGN.md)')
    text = text.replace(b'](../../modern_placement/04_backward/history.py)',
                        b'](../04_backward/history.py)')
    text = text.replace(b'](../../historical_network/06_replay/direct.py)',
                        b'](../06_replay/direct.py)')
    return hashlib.sha256(text).hexdigest()


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows, fields=None):
    rows = list(rows)
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def assemble():
    raw, inventory = {}, []

    def add(key, source, revision, data):
        require(key not in raw, key)
        raw[key] = data
        inventory.append(dict(key=key, source=source, accession=revision, size_bytes=str(len(data)),
                              sha256=hashlib.sha256(data).hexdigest()))

    def table(key):
        return list(csv.DictReader(io.StringIO(raw[key].decode()), delimiter="\t"))

    for key, path in {"prior": "15_erfurt_transmissions/outputs/inputs",
                      "products": "15_erfurt_transmissions/outputs/products",
                      "positive": "15_erfurt_transmissions/outputs/direction",
                      "locked": "08_single_seed/outputs/modern_lock",
                      "labels": "03_blind/outputs/labels", "dupes": "03_blind/outputs/duplicate_audit",
                      "grids": "04_backward/outputs/grids", "windows": "04_backward/outputs/windows",
                      "early": "04_backward/outputs/inputs"}.items():
        name = f"modern_placement/{path}.tsv"
        add(key, name, BASE, subprocess.check_output(["git","-C",ROOT,"show",BASE+":"+name]))
    old = {r["key"]:r for r in table("prior")}
    old["roster"] = next(r for r in table("early") if r["key"]=="roster")
    for k in ("quality","roster","map","archaeology","replay","intervals","check","audit","partition",
              "imputation","identity"):
        r = old[k]
        add(k, r["source"], BASE, subprocess.check_output(["git","-C",ROOT,"show",BASE+":"+r["source"]]))
        require(inventory[-1]["sha256"] == r["sha256"], k)
    for k, path in (("islands","network/outputs/people.tsv"),
                    ("island_files","adaptive/outputs/marianas/sources.tsv")):
        name = "02_pacific/"+path
        add(k, name, "adna-cross-site-kinship "+PAC,
            subprocess.check_output(["git","-C",ROOT.parent/"adna-cross-site-kinship","show",PAC+":"+name]))
    release = ROOT.parent/"genetic-networks/releases"/RELEASE
    for k, name in (("panel","merged.jsonl"),("sources","manifest.tsv"),("checks","checksums.tsv")):
        add(k, name, "genetic-networks "+RELEASE, (release/name).read_bytes())
    require(inventory[-3]["sha256"]==PANEL==next(r["sha256"] for r in table("checks")
                                                if r["file"]=="merged.jsonl"), "network digest")
    for k in ("matrix","snp","annotation","reserved",*(f"h5_{i}" for i in range(1,23))):
        inventory.append(old[k])
    for r in table("products"):
        if r["family"] == "A":
            inventory.append(dict(key=r["file"], source=r["file"], accession="Study 15 family A "+BASE,
                                  size_bytes=r["size_bytes"], sha256=r["sha256"]))
    for name, accession, size in [("AA.npz","Behar 2013 khazar3",184077540),
                                  ("BB.npz","Bray GSE23636",46843344)]:
        inventory.append(dict(key=name, source=name, accession=accession+" Study 4 aligned array",
                              size_bytes=str(size), sha256=next(r["sha256"] for r in table("locked")
                                                                if r["file"]==name)))
    r = next(r for r in table("island_files") if r["input_id"]=="pacific.npz")
    inventory.append(dict(key="pacific", source="pacific.npz", accession=old["snp"]["accession"],
                          size_bytes=r["size_bytes"], sha256=r["sha256"]))
    return raw, inventory


if __name__ == "__main__":
    records, rows = assemble()
    manifest = OUT/"inputs.tsv"
    if manifest.exists():
        require(read(manifest)==rows, "source inventory differs from registration")
    else:
        save(manifest,rows)
    REF.mkdir(parents=True)
    for key, data in records.items():
        (REF/key).write_bytes(data)
    print(len(records), "staged sources,", len(rows), "total inputs")
