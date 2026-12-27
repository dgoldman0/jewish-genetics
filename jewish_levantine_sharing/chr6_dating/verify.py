"""Verify the saved public results and crossover calculations without large inputs."""
import csv
import hashlib
import itertools
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/"outputs"
SURVEY = ROOT/"historical_network/22_levant_medieval_jewish_geva/outputs"
RECON = HERE.parent/"chr6_reconstruction/outputs"
DATES = (-999, -499, 1, 300, 600)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(all(None not in r and None not in r.values() for r in rows), p)
    return rows


def table(name):
    return read(OUT/(name+".tsv"))


def select(rows, **filters):
    return [r for r in rows if all(r[k] == str(v) for k, v in filters.items())]


def one(rows, **filters):
    r, = select(rows, **filters)
    return r


def check(row, **fields):
    require(select([row], **fields), (row, fields))


def close(value, expected, tol=1e-6):
    require(abs(float(value)-expected) <= tol, (value, expected, tol))


def provenance():
    manifest = read(HERE/"checksums.tsv")
    hashes = {r["file"]: r["sha256"] for r in manifest}
    require(len(hashes) == len(manifest) and hashes == {p.name: sha(p) for p in OUT.glob("*.tsv")},
            "Output file set or checksum changed")
    known = {r["input"]: r["sha256"] for r in read(RECON/"inputs.tsv")}
    known.update({r["filename"]: r["sha256"] for r in read(SURVEY/"inputs.tsv")})
    for r in table("inputs"):
        name = r["input"]
        require(int(r["bytes"]) > 0 and len(bytes.fromhex(r["sha256"])) == 32, name)
        if "/" in name or name == "DESIGN.md":
            p = (HERE if name == "DESIGN.md" else ROOT)/name
            require(sha(p) == r["sha256"] and int(r["bytes"]) == p.stat().st_size, name)
        elif name in known:
            require(known[name] == r["sha256"], name)
    require(len(table("inputs")) == len({r["input"] for r in table("inputs")}), "Repeated input")
    require(table("controls") == read(SURVEY/"stage2_geva_controls.tsv"), "Control replay")
    pair = one(read(SURVEY/"stage1_cluster_carriers.tsv"), cluster_id="CL06_R3359_100Mb",
               carrier_id="ROQ4")
    check(pair, levant_anchor="R3359.SG", ancibd_len_cm=5.993, ancibd_start_bp=100289626,
          ancibd_end_bp=106369045)
    check(one(read(SURVEY/"stage1_multicarrier_clusters.tsv"), cluster_id="CL06_R3359_100Mb"),
          n_hc_mj_ge4=1, mj_carriers_ge4="ROQ4")


def carriers():
    all_rows = table("carriers")
    panels = {"KG": (2504, 503, 10, 30, 244), "HGDP": (929, 237, 9, 34, 241)}
    windows = {r["window"]: (int(r["first"]), int(r["last"])) for r in table("windows")}
    require(len(all_rows) == 96 and len(windows) == 4, "Missing carrier comparisons")
    source = read(RECON/"haplotype.tsv")
    for panel, (n, old, dip, phased, aligned) in panels.items():
        for subset, typ, win, tv in itertools.product(("all", "prior"), ("four", "historical", "survey"),
                                                       windows, (0, 1)):
            row = one(all_rows, panel=panel, subset=subset, template=typ, window=win, tv=tv)
            check(row, people=n if subset == "all" else old)
            if typ != "survey":
                key = "conditional_base" if typ == "four" else "historical_pair"
                lo, hi = windows[win]
                check(row, sites=sum(lo <= int(x["bp"]) <= hi and int(x["tv"]) >= tv
                                     and x[key] in "ACGT" for x in source))
            require(0 < int(row["usable"]) <= int(row["people"]), row)
            require(int(row["min_used"]) <= int(row["max_used"]) <= int(row["aligned"])
                    <= int(row["sites"]), row)
            if (panel, subset, typ) != ("HGDP", "prior", "survey"):
                require(10*int(row["min_used"]) >= 9*int(row["sites"]), row)
            require(int(row["dip_min"]) <= int(row["phased_min"]), row)
            if not tv:
                check(row, phased_le1=0, dip_le1=0, people_phased_le1=0)
            if subset == "prior" and typ == "survey" and win == "full" and not tv:
                check(row, dip0=0, dip_le2=0)
        primary = select(all_rows, panel=panel, subset="all", template="four", window="after_six")
        check(one(primary, tv=0), usable=n, sites=244, aligned=aligned, dip_min=dip, phased_min=phased)
        check(one(primary, tv=1), sites=51, phased_min=6)
        check(one(table("planted"), panel=panel), planted=32, recovered=32, rejected_at_two=32)
        check(one(table("branch_gate"), panel=panel), copies=0, people=0, two_people=0)
    require(not table("followup"), "Unexpected primary carrier")


def mutations():
    variants = table("alleles")
    seq = [r for r in read(RECON/"sequence.tsv")
           if int(r["bp"]) > 100403514 and r["conditional_base"] != "."]
    require(len(seq) == len(variants) == 244, "Primary markers")
    freq = []
    for src, v in zip(seq, variants):
        check(v, **{k: src[k] for k in ("bp", "ref", "alt", "rsid", "tv", "raw_matches")},
              base=src["conditional_base"], modern_agrees=1, raw_n=src["raw_observations"])
        require(v["base"] == src["modern_phase"], src)
        count = int(v["alt_5008"])
        freq.append(count if v["base"] == v["alt"] else 5008-count)
        polar = v["aa"] == v["ref"] and v["base"] == v["alt"]
        check(v, derived_alt=int(polar), eligible=int(polar and 4 <= int(v["alt_400"]) <= 39))
    require(min(freq) == 537, "Lowest allele count")
    hit = one(variants, eligible=1)
    check(hit, rsid="rs1415483", bp=102113164, alt_400=28, alt_5008=623, tv=0, raw_matches=0)
    check(one(table("selected"), selection="overall"), eligible=1, bp=hit["bp"])
    for group in ("both_observed", "transversion"):
        check(one(table("selected"), selection=group), eligible=0, bp=".")
    check(one(table("evidence")), aa_kg="C", aa_chimp="C", aa_ensembl="C",
          hgdp_id=hit["rsid"], R3359="CT", ROQ4="CT", R3359_raw=".", ROQ4_raw="C",
          B0418="CT", B0462="TT")
    check(one(table("geva_inputs"), file="kg.vcf"), n_markers=55831, people=200)
    repeats = table("repeats")
    require(len(repeats) == 4 and len(select(repeats, exact_match=1, seed=1907)) == 4, repeats)
    for ne, clock, filt in itertools.product((5000, 10000, 20000), "MRJ", (0, 1)):
        r = one(table("ages"), ne=ne, clock=clock, filtered=filt)
        check(r, pos_bp=hit["bp"], ac_geva=28)
        require(0 < int(r["n_concordant"]) <= math.comb(28, 2) and
                0 < int(r["n_discordant"]) <= 10000, r)
        close(r["median_yr"], float(r["median_gen"])*28, .65)
    for f, yr in ((0, 36522), (1, 112366)):
        close(one(table("ages"), ne=10000, clock="J", filtered=f)["median_yr"], yr)


def survival(model, r, length):
    return math.exp(-r*length)*(1+r*length if model == "locus" else 1)


def lengths():
    check(one(table("replay"), pair="pooled"), mrca_star_ce=595, mrca_corr_ce=659, mrca_trunc4_ce=122)
    check(one(table("replay"), pair="R3359_ROQ4"), n_arms=2, mrca_trunc4_ce=146)
    trim = {r["window"]: float(r["cm_trim_left"]) for r in table("windows")}
    spans = dict(measured=5.993, after_six=5.993-trim["after_six"], trim250k=5.993-trim["trim250k"],
                 minus_half=5.493, plus_half=6.493)
    cases = table("lengths")
    require(len(cases) == 270 and len(table("dates")) == len(table("calibration")) == 30, "Date grid")
    for name, s, gen, model, k in itertools.product(spans, (741, 680, 827), (28, 25, 30),
                                                     ("tract", "locus"), (0, 4, 5)):
        case = one(cases, span=name, syria_ce=s, gen_years=gen, model=model, cutoff=k)
        length = spans[name]
        close(case["length_cm"], length)
        def rate(y):
            return (s+1348-2*y)/(100*gen)
        def tail(r):
            return survival(model, r, length)/survival(model, r, k)
        def density(r):
            base = r*math.exp(-r*length)
            return base*(r*length if model == "locus" else 1)/survival(model, r, k)
        r = float(case["ml_path"])/100
        close(case["peak_year"], (s+1348-r*100*gen)/2, .0006)
        for j in (.999, 1.001):
            require(density(r*j) <= density(r) or r*j < rate(s), case)
        close(tail(rate(float(case["early95"]))), .025, .00001)
        late = float(case["late95"])
        require(late <= s, case)
        if late < s:
            close(tail(rate(late)), .975, .00001)
        else:
            require(tail(rate(s)) <= .975, case)
        if (name, s, gen) != ("measured", 741, 28):
            continue
        for y in DATES:
            row = one(table("dates"), year=y, model=model, cutoff=k)
            sim = one(table("calibration"), year=y, model=model, cutoff=k)
            close(row["relative"], density(rate(y))/density(r))
            close(row["tail"], tail(rate(y)))
            close(row["pass_prob"], survival(model, rate(y), k))
            check(sim, expected_tail=row["tail"], expected_pass=row["pass_prob"], draws=1000000)
            for p, est, n in ((float(row["pass_prob"]), int(sim["passed"])/1e6, 1000000),
                              (float(row["tail"]), float(sim["actual_tail"]), int(sim["passed"])),
                              (.95, float(sim["coverage95"]), int(sim["passed"]))):
                close(est, p, 6*math.sqrt(p*(1-p)/n)+1/n)
            if k:
                check(row, inside95=1)
                require(.4 < float(row["relative"]) <= 1, row)


if __name__ == "__main__":
    provenance()
    carriers()
    mutations()
    lengths()
    print("Verified checksums, 96 carrier comparisons, marker selection, GEVA results and controls, "
          "270 length scenarios and 30 date comparisons.")
