"""Check the compact public reconstruction without genotypes or a phasing installation."""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
PRIOR = HERE.parent/"outputs"
BASES = set("ACGT")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(rows and all(None not in row and None not in row.values() for row in rows), path)
    return rows


def table(name):
    return read(OUT/f"{name}.tsv")


def find(name, **values):
    answer, = [r for r in table(name) if all(r[k] == str(v) for k, v in values.items())]
    return answer


def check(r, **counts):
    for k, n in counts.items():
        require(int(r[k]) == n, (k, n, r))


def provenance():
    frozen = {r["file"]: r["sha256"] for r in read(HERE/"checksums.tsv")}
    require(set(frozen) == {p.name for p in OUT.glob("*.tsv")}, "Output inventory")
    for name, h in frozen.items():
        require(sha256((OUT/name).read_bytes()).hexdigest() == h, name)
        read(OUT/name)
    inputs = table("inputs")
    require(len(inputs) == len({r["input"] for r in inputs}), "Repeated source")
    for r in inputs:
        name, src, h = r["input"], r["source"], r["sha256"]
        require(int(r["bytes"]) > 0 and len(h) == 64 and int(h, 16), name)
        path = None
        if src.startswith("jewish_levantine_sharing at"):
            path = PRIOR/name
        elif src.startswith("historical_network/"):
            path = HERE.parents[1]/src
        elif src.startswith("jewish_founder_populations/"):
            path = HERE.parents[1]/src/name
        if path:
            require(sha256(path.read_bytes()).hexdigest() == h, name)
    samples = {r["sample"]: r for r in read(PRIOR/"samples.tsv")}
    require(len(table("samples")) == len(table("historical_qc")) == 5, "Historical registry")
    for r in table("samples"):
        require(samples[r["sample"]] == r and r["build"] == "GRCh37", r["sample"])
        check(find("historical_qc", sample=r["sample"]), dosage_disagreement=0)
    print(f"{len(frozen)} tables verified and {len(inputs)} input identities recorded.")


def counts(ch):
    rows = table("haplotype" if ch == 6 else "chr4_control")
    test = "T17" if ch == 6 else "T26"
    r, = [r for r in read(PRIOR/"intervals.tsv") if r["test"] == test]
    lo, hi = int(r["start_bp"]), int(r["end_bp"])
    bp = [int(t["bp"]) for t in rows]
    require(bp == sorted(set(bp)) and lo <= bp[0] <= bp[-1] <= hi, test)
    for row in rows:
        alleles = {row["ref"], row["alt"]}
        require(len(alleles) == 2 and alleles <= BASES and int(row["chrom"]) == ch, row)
        check(row, tv=int(alleles not in (set("AG"), set("TC"))))
        h, m = row["historical_pair"], row["modern_pair"]
        require({h, m} <= alleles | {"?", "."}, row)
        present = {h, m} & alleles
        require(len(present) < 2, row)
        status = "incomplete" if "." in (h, m) else "forced" if present else "all_het"
        base = next(iter(present)) if status == "forced" else "."
        how = "." if base == "." else "historical" if m == "?" else "modern" if h == "?" else "both"
        require((row["status"], row["conditional_base"], row["decides"]) == (status, base, how), row)
        pred = row["modern_phase_only"]
        require(pred == "." or (m == "?" and pred in alleles), row)
        n = int(row["raw_observations"])
        require(n in (0, 1, 2) and (row["grid"] == "original" or n == 0), row)
        require(0 <= int(row["raw_matches"]) <= n if base != "." else row["raw_matches"] == ".", row)
    for key in ("all", "original", "other", "array_2M", "tv", "gp999", "two_raw", "two_raw_tv"):
        def chosen(t):
            if key == "all":
                return True
            if key in ("tv", "gp999"):
                return t["tv" if key == "tv" else "both_gp999"] == "1"
            if key.startswith("two_raw"):
                return t["raw_observations"] == "2" and (key == "two_raw" or t["tv"] == "1")
            return t["grid"] == key
        sub = [t for t in rows if chosen(t)]
        joint = [t for t in sub if t["status"] != "incomplete"]
        f = [t for t in joint if t["conditional_base"] != "."]
        tests = [t for t in f if t["modern_phase_only"] != "."]
        decides = Counter(t["decides"] for t in joint)
        raw = Counter(t["raw_matches"] for t in f if t["raw_observations"] == "2")
        check(find("summary", chrom=ch, sites=key), union=len(sub), joint=len(joint), forced=len(f),
              all_het=len(joint)-len(f), conflict=0, hist_bad=0, modern_bad=0,
              historical=sum(t["historical_pair"] != "." for t in sub),
              hist_forced=sum(t["historical_pair"] in BASES for t in sub),
              modern=sum(t["modern_pair"] != "." for t in sub),
              modern_forced=sum(t["modern_pair"] in BASES for t in sub),
              historical_decides=decides["historical"], modern_decides=decides["modern"],
              both=decides["both"], phase_test=len(tests),
              phase_agree=sum(t["conditional_base"] == t["modern_phase_only"] for t in tests),
              phase_at_all_het=sum(t["status"] == "all_het" and t["modern_phase_only"] != "." for t in joint),
              raw_both=raw["2"], raw_one=raw["1"], raw_neither=raw["0"])
    panel = find("panels", chrom=ch)
    check(panel, original_genotypes_checked=467*int(panel["discovery"]))
    for name, grid in [("copy_counts", "original"), ("withheld", "other")]:
        prior, = [t for t in read(PRIOR/f"{name}.tsv") if t["test"] == test and
                  (t.get("people") or t["first"]+","+t["second"]) == panel["left"]+","+panel["right"]]
        keys = ("modern", "joint", "tv") if grid == "original" else ("called", "with_history", "history_tv")
        n, j, tv = [int(prior[k]) for k in keys]
        check(find("summary", chrom=ch, sites=grid), modern=n, joint=j)
        require(sum(t["grid"] == grid and t["tv"] == "1" and t["status"] != "incomplete"
                    for t in rows) == tv, test)
    return [t for t in rows if t["status"] != "incomplete"]


def control(ch):
    p = find("panels", chrom=ch)
    for side, seeds in enumerate(((13091, 14533, 30919), (40973, 29269, 52811))):
        jobs = [find("phasing", chrom=ch, side=side, seed=s) for s in seeds]
        require(len({r["input_sha256"] for r in jobs}) == 1, "Inconsistent Beagle input")
        for job in jobs:
            check(job, markers=int(p["flank_included"]), subjects=int(p["background"])+151)
    for run in (1, 2, 3):
        for label in ("original", "other", "other_tv"):
            row = find("orientations", chrom=ch, run=run, sites=label)
            check(row, unique=1)
            n, best = int(row["markers"]), int(row["selected"])
            require(best < min(int(row[k]) for k in ("swap_left", "swap_right")), row)
            if label == "original":
                require(best < int(row["swap_both"]), row)
            elif label == "other":
                require(best*20 <= n, row)
    calibration = find("controls", chrom=ch, sites="all")
    check(calibration, shared_pairs=150, shared_pass=0 if ch == 6 else 2,
          rotated_pairs=150, rotated_pass=0, actual_pass=1)
    require(int(calibration["simulated_correct"])*20 < int(calibration["simulated_proposed"])*19,
            "Unexpected 95 percent recovery")
    n = int(calibration["simulated_double_het"])
    check(find("known_phase", chrom=ch), shared_pairs=150, shared_pass=150, rotated_pairs=150,
          rotated_pass=0, simulated_double_het=n, simulated_proposed=n, simulated_correct=n)
    scores = [r for r in table("phase_review") if int(r["chrom"]) == ch]
    require(len(scores) == sum(int(r["eligible"]) for r in scores) == 12, "Phase review")
    require(sum(r["event"] == "continuous" for r in scores) == (12 if ch == 6 else 10), ch)


def sequence(joint, with_vcf):
    seq = table("sequence")
    require(len(seq) == len(joint) == len({r["rsid"] for r in seq}) == 269, "Joint markers")
    for r, parent in zip(seq, joint):
        require(all(r[k] == parent[k] for k in r.keys() & parent.keys()), "Wrong marker")
        expected = parent["modern_phase_only"] if parent["modern_pair"] == "?" else parent["modern_pair"]
        require(r["modern_phase"] == expected and expected in BASES, r)
        discordant = r["conditional_base"] not in (expected, ".")
        require(r["excludes_modern_phase"] == ("R3359.SG" if discordant else "."), r)
        check(r, erfurt_overlap=int(102609098 <= int(r["bp"]) <= 106350725))
    check(find("summary", chrom=6, sites="all"), forced=257, both=196, historical_decides=35,
          modern_decides=26, all_het=12, phase_test=35, phase_agree=29, phase_at_all_het=12)
    for name, group in (("all", seq), ("first_250kb", [s for s in seq if int(s["bp"]) < 100539626]),
                        ("remainder", [s for s in seq if int(s["bp"]) >= 100539626]),
                        ("tv", [s for s in seq if s["tv"] == "1"])):
        fixed = [s for s in group if s["conditional_base"] != "."]
        errors = sum(s["conditional_base"] != s["modern_phase"] for s in fixed)
        check(find("local_checks", chrom=6, segment=name, run="stable"),
              joint=len(group), fixed=len(fixed), compared=len(fixed), disagree=errors,
              double_het_errors=errors, constrained_double_het=sum(s["decides"] == "historical" for s in group))
    check(find("local_checks", chrom=6, segment="remainder", run="stable"), fixed=239, disagree=0)
    check(find("historical_checks", person="R3359.SG", segment="all", coverage="joint"),
          tested=269, excluded=6, excluded_tv=1, raw_at_exclusions=1, raw_confirms_exclusion=1)
    check(find("historical_checks", person="ROQ4", segment="all", coverage="any"), tested=301, excluded=0)
    check(find("comparators", person="I13865.AG", segment="earlier_overlap", template="historical"),
          called=848, conflicts=0, tv=156, tv_conflicts=0)
    classify = Counter(s["erfurt_open_check"] for s in seq
                       if s["conditional_base"] == "." and s["erfurt_overlap"] == "1")
    require(classify == {"both": 6, "missing": 3}, classify)
    if with_vcf:
        import subprocess
        path = HERE/"work/chr6_conditional.vcf"
        lines = subprocess.check_output(["bcftools", "query", "-f", "%CHROM %POS %ID %REF %ALT [%GT]\n",
                                         str(path)], text=True).splitlines()
        require(len(lines) == len(seq), "VCF records")
        for s, line in zip(seq, lines):
            *fields, gt = line.split()
            require(fields == [s[k] for k in ("chrom", "bp", "rsid", "ref", "alt")], fields)
            require({"0": s["ref"], "1": s["alt"], ".": "."}[gt] == s["conditional_base"], line)
        print("All 269 haploid VCF records matched the conditional calls via bcftools.")


if __name__ == "__main__":
    provenance()
    for chrom in (4, 6):
        joint = counts(chrom)
        control(chrom)
        print(f"Chromosome {chrom} reproduced {len(joint)} joint markers and both control outcomes.")
    sequence(joint, "--vcf" in sys.argv)
    print("257 conditional bases, 12 unresolved sites and six modern phase discrepancies verified.")
