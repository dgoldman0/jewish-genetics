"""Look for corroboration at positions absent from the primary imputation export."""
from collections import Counter
from xml.etree import ElementTree
from zipfile import ZipFile

from cyvcf2 import VCF
import numpy as np

from controls import thin
from matching import membership
from reconstruct import Region, START, END, TV, ALLOWED
from registry import EXTRA, TRIO, SURVEY, check, master, read, write
from scoring import Scores, decimal, PARTS


class Supplement(Region):
    def __init__(self, region, bcf, snp, panel, people, digest):
        self.ids = region.ids
        file = VCF(str(bcf))
        check(file.samples == region.ids, "imputation sample order")
        old = {pos: j for j, pos in enumerate(region.pos)}
        new, seen = [], set()
        for var in file(f"10:{START}-{END}"):
            if len(var.ALT) != 1:
                continue
            ref, alt = var.REF, var.ALT[0]
            if var.POS in old:
                j = old[var.POS]
                if (ref, alt) == (region.ref[j], region.alt[j]):
                    check(np.array_equal(var.format("GP"), region.gp[j]), "probability agreement")
                    seen.add(j)
            elif ref+alt in ALLOWED:
                f = var.INFO.get("RAF")
                if .05 <= f <= .95:
                    new.append((var.POS, ref, alt, f, var.format("GP").copy()))
        file.close()
        check(len(seen) == len(old), "matched original genotypes")
        pos, ref, alt, freq, gp = map(np.array, zip(*new))
        unique, count = np.unique(pos, return_counts=True)
        use = np.isin(pos, unique[count == 1])
        self.pos, self.freq = pos[use], freq[use]
        self.cm = np.interp(self.pos, region.pos, region.cm)
        self.quarter = np.searchsorted(np.linspace(102.03, 118.43, 5)[1:-1], self.cm, side="right")
        self.tv = np.array([r+a in TV for r, a in zip(ref[use], alt[use])])
        self.dosage = gp[use].argmax(axis=2)
        self.sure = gp[use].max(axis=2) >= .99
        self.raw = self.align(snp, panel, people, digest, ref[use], alt[use])
        check(self.projected.sum() == 387 and not np.intersect1d(region.pos, self.pos).size,
              "separate marker positions")
        self.overlap = len(seen)


def selection(row):
    if row["group"] == "carrier":
        return False
    if row["eligible"] != "1":
        return (row["group"] == "additional" and row["issues"] == "ok" and
                int(row["peers"]) >= 30 and row["coverage"] == "0" and
                float(row["s_ts"]) > float(row["top_ts"]) and
                all(float(row["ll_"+k]) > 0 for k in ("ts", "tv", "left", "right", "all")))
    return (float(row["ll_ts"]) > 0 or float(row["ll_all"]) > 0 or
            row["left_only_test"] == "1" or row["right_only_test"] == "1")


def label(row):
    if row["issues"] == "alias":
        return "alias"
    if row["coverage"] == "0":
        return "sparse"
    if row["discovery"] == "1":
        return "transition"
    if row["left_only_test"] == "1":
        return "left"
    if row["right_only_test"] == "1":
        return "right"
    return "near"


def signs(i, scores, background, group):
    row = dict(master_id=scores.people[i]["master_id"], group=group)
    for k in PARTS:
        other = background & np.isfinite(scores.scaled[k])
        other[i] = False
        row["n_"+k] = scores.size[k][i]
        row["ll_"+k] = decimal(scores.ll[k][i]) if row["n_"+k] else "NA"
        row["s_"+k] = decimal(scores.scaled[k][i])
        row["rank_"+k] = (1 + int((scores.scaled[k][other] >= scores.scaled[k][i]).sum())
                          if row["n_"+k] else "NA")
        row["field_"+k] = int(other.sum()) + int(row["n_"+k] > 0)
    return row


def polish_dates(path):
    with ZipFile(path) as z:
        text = ElementTree.fromstring(z.read("xl/sharedStrings.xml"))
        strings = ["".join(x.itertext()) for x in text]
        cells = ElementTree.fromstring(z.read("xl/worksheets/sheet1.xml"))
        lookup = {}
        for row in cells.findall(".//{*}row"):
            fields = {}
            for c in row.findall("{*}c"):
                val = c.findtext("{*}v")
                if val is not None:
                    fields[c.get("r").rstrip("0123456789")] = strings[int(val)] if c.get("t") == "s" else val
            if "A" in fields:
                lookup[fields["A"]] = (row.get("r"), fields.get("N", "NA"))
        return lookup


def context(opt, people, selected):
    archive = [line.split()[0] for line in opt.snp.with_suffix(".ind").read_text().splitlines()]
    qc = {master(r["genetic_id"]) for file in EXTRA[1:] for r in read(opt.repo / file)}
    earlier = {r["genetic_id"]: r for r in read(opt.repo / EXTRA[0])}
    families = Counter(p["family"] for p in people if p["master_id"] == p["representative"])
    pairs = read(opt.repo / SURVEY / "recurring.tsv")
    poland = polish_dates(opt.repo / "diaspora_survey/work/poland.xlsx")
    for i, kind in selected.items():
        p = people[i]
        key = p["master_id"]
        gid = p["genetic_id"]
        check(archive[int(p["source_row"])] == gid, "source row " + gid)
        assays = [a for a in archive if master(a) == key and a != gid]
        related = [r["b"] if r["a"] == key else r["a"] for r in pairs if key in (r["a"], r["b"])]
        info = {k: p[k] for k in ("master_id", "genetic_id", "representative", "area", "locality",
                                 "lo", "hi", "date_check", "basis", "sex", "assay", "release",
                                 "warning", "review", "mt", "x", "hapcon", "damage_estimate", "source")}
        date_row, date = poland.get(key, ("NA", "NA"))
        yield dict(group=kind, **info, other_assays=",".join(assays) or "none",
                   other_family_members=families[p["family"]]-1, recurring=",".join(related) or "none",
                   earlier_diploid=int(key in qc), polish_row=date_row, polish_date=date,
                   profile_distance=earlier.get(gid, {}).get("min_dist4D_MedJew", "NA"))


def check_extra(opt, out, people, region, digest):
    extra = Supplement(region, opt.bcf, opt.snp, opt.panel, people, digest)
    roots = membership(opt.repo, len(people))
    primary = read(out / "screen.tsv")
    ids = [p["master_id"] for p in people]
    check([r["master_id"] for r in primary] == ids, "primary order")
    focus = {r["master_id"] for r in primary if selection(r)}
    selected = {i: label(r) for i, r in enumerate(primary) if r["representative"] in focus}
    write(out, "context", list(context(opt, people, selected)))
    controls, checks, templates = [], [], []
    rng = np.random.default_rng(101642)
    for omit in (*TRIO, None):
        training = [k for k in TRIO if k != omit]
        fixed, allele, _ = region.reconstruct(training)
        primary_scores = Scores(region, people, roots, fixed, allele)
        fixed, allele, record = extra.reconstruct(training)
        templates.append(dict(checked_original=extra.overlap, extra_grid=extra.projected.sum(), **record))
        secondary = Scores(extra, people, roots, fixed, allele, primary_scores.controls)
        if omit:
            i = ids.index(master(omit))
            controls.extend(thin(primary_scores, roots, i, rng))
            checks.append(signs(i, secondary, primary_scores.background, "withheld"))
        else:
            check({i for i, kind in selected.items() if kind == "sparse"} ==
                  {i for i in np.flatnonzero(primary_scores.low_signal) if people[i]["group"] == "additional"},
                  "coverage diagnostic")
            for i, kind in selected.items():
                checks.append(signs(i, secondary, primary_scores.background, kind))
        del primary_scores, secondary
    write(out, "thinning", controls)
    write(out, "extra", checks)
    write(out, "extra_templates", templates)
    for row in checks:
        k = row["group"] if row["group"] in ("left", "right") else "all"
        print(row["master_id"], k, row["n_"+k], "score", row["s_"+k], "LLR", row["ll_"+k])
