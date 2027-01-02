"""Inputs and interval list for the I34375 study. All coordinates are GRCh37, inclusive."""

import csv
import hashlib
import json
import os
from pathlib import Path

BASE = Path(__file__).resolve().parent
WORK = BASE / "work"
OUT = WORK / "results"
JG = Path(os.getenv("JEWISH", "."))
REG = Path(os.getenv("REGISTRY", "."))
COLLECTION = "5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
BUNDLE = "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33"
REL = REG / "releases" / COLLECTION
DER = JG / "shared_public/derived_calls"
FOCAL = DER / "se_wave2_i34375_prjeb106907"
MJ = DER / "norwich_prjeb55223/ancibd_h5_35"
SE = JG / "se_2075bp_cohort"
SW = Path(os.environ.get("SWEEP", JG / "akbari_jewish_sweep/work"))
MED = JG / "medieval_jewish_kinship"
AK = "I34375"
TRIO = (AK, "I13867", "I13870")
CORE = (22, 32574274, 45127816)
POSITIVE = ("ROQ4", "I13862", "I14738")
PC = [("I13869", "I14904"), ("I14850", "I14853")]
GROUPS = PC + [("I14741", "I14903"), ("SB605", "SB676"), ("ROQ2", "ROQ13")]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows, fields=None):
    with path.open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def record(path, name):
    return dict(input=name, bytes=path.stat().st_size, sha256=digest(path))


def versions():
    import adaptive_kinship
    import genetic_kinship
    import genetic_network

    versions = [m.__version__ for m in (genetic_network, genetic_kinship, adaptive_kinship)]
    print("Discovery, Genetic Kinship, Adaptive Kinship", *versions, flush=True)
    assert versions == ["0.10.0", "0.2.7", "0.6.0"]


def prepare():
    versions()
    OUT.mkdir(parents=True, exist_ok=True)
    files = {}
    for p in (
        "checksums.tsv",
        "merged.jsonl",
        "membership.tsv",
        "context/merged/pedigrees.jsonl",
        "context/merged/relationships.tsv",
        "context/merged/date_overrides.tsv",
        "context/merged/historical_profiles.tsv",
        "context/merged/validation.jsonl",
    ):
        files["registry/" + p] = REL / p
    bundle = Path(os.environ["BUNDLE_DIR"])
    files["registry/merge_manifest.tsv"] = bundle / "merge_manifest.tsv"
    for p in ["panel.npz", "panel.tsv", "markers.snp"]:
        files["sweep/" + p] = SW / "bundle_full_mj" / p
    files["sweep/embedding.npz"] = SW / "fit_full_mj/embedding.npz"
    for p in ["capture.tsv", "identity_audit.tsv", "inputs.tsv"]:
        files["capture/" + p] = Path(os.environ["AKBARI"]) / "outputs" / p
    for p in [
        "stage5_i34375_pair_ancibd.tsv",
        "stage5b_followup_ancibd_raw2m_audit.tsv",
        "stage1_download_provenance.tsv",
    ]:
        files["followup/" + p] = SE / "outputs/followup" / p
    files["followup/stage1_imputation_qc.tsv"] = SE / "outputs/followup/stage1_imputation_qc.tsv"
    files["sweep/prepare.py"] = JG / "akbari_jewish_sweep/scripts/02_prepare_bundles_and_anchors.py"
    files["sweep/fit.py"] = JG / "akbari_jewish_sweep/scripts/03_sweep_kinship_and_stage2.py"
    files["discovery/stage2_validate.py"] = (
        Path(os.environ["DISCOVERY"]) / "tools/stage2_validate.py"
    )
    files["medieval/ancibd_segments.tsv"] = (
        JG / "tarrega_erfurt_kinship" / "03_diploid_imputation_ancibd/outputs/ancibd_segments.tsv"
    )
    records = [record(p, label) for label, p in files.items()]
    hashes = {r["input"]: r["sha256"] for r in records}
    assert hashes["registry/checksums.tsv"] == COLLECTION
    assert hashes["registry/merge_manifest.tsv"] == BUNDLE
    assert (
        hashes["registry/merged.jsonl"]
        == "66c2e6fa6791ca7244814783ac76ebdd4cca0c81e6a85e9c5dface320fafef7e"
    )
    assert (
        hashes["sweep/panel.npz"]
        == "90bc8c5af03e252cb08b89a8d60e219a1a4b51dd6fddcc250d4b8363e91c2578"
    )
    assert (
        hashes["sweep/markers.snp"]
        == "d7a3c7c2217ae8a4e1a4fa7c9d0c6bc83e713c67867c976da6d9cb6474c126db"
    )
    assert (
        hashes["sweep/panel.tsv"]
        == "28a50b469f9f674857e64d6c286794303a5c1227fa73757e6af21fe7b7401d9f"
    )
    assert (
        hashes["discovery/stage2_validate.py"]
        == "3529729a2260a194c0a0edf547c2eca245bf14996ee60ad95b23e5f3a3282e42"
    )
    write(WORK / "base.tsv", records)
    (cap,) = [r for r in read(files["capture/capture.tsv"]) if r["master_id"] == AK]
    assert cap["run_accession"] == "ERR16127932" and cap["registry_held"] == "0"
    assert not any(AK in r["a"] + r["b"] for r in read(files["capture/identity_audit.tsv"]))
    # The public pair table retains all 34 comparisons, including zero matches.
    roster = {
        r["target_id"]: r
        for r in read(files["followup/stage5_i34375_pair_ancibd.tsv"])
        if r["target_stratum"].startswith("MJ_")
    }
    ids = (WORK / "imputed_order.txt").read_text().splitlines()
    assert set(ids) == set(roster) and "I14852.AG.TW" in ids
    (qc,) = [r for r in read(files["followup/stage1_imputation_qc.tsv"]) if r["sample_id"] == AK]
    group = {k: r["target_stratum"] for k, r in roster.items()} | {AK: "Focal"}
    quality = {k: float(r["target_gp99"]) for k, r in roster.items()} | {
        AK: float(qc["aut_gp99_frac"])
    }
    assert len(ids) == len(set(s.split(".")[0] for s in ids)) == 34
    panel = read(files["sweep/panel.tsv"])
    assert len(panel) == 9468
    profiles = {
        r["genetic_id"]: r for r in read(files["registry/context/merged/historical_profiles.tsv"])
    }
    membership = {r["id"]: r for r in read(files["registry/membership.tsv"])}
    people = {}
    for s in [AK] + ids:
        master = s.split(".")[0]
        (row,) = [r for r in panel if r["master_id"] == master]
        assert row["identity_held"] == "0" and row["role"] == "PRIMARY"
        obs = row["genetic_id"]
        reg = obs.removesuffix("_clean")
        if master not in (AK, "ROQ1"):
            assert reg in membership and profiles[reg]["master_id"] == master
        prof = profiles.get(reg, {})
        people[master] = dict(
            person=master,
            imputed=s,
            observed=obs,
            group=group[s],
            gp99=quality[s],
            registry=membership.get(reg, {}).get("panels", "outside_release"),
            reported=prof.get("date_raw", "mean 396 BP" if s == AK else "1348 CE"),
            source=prof.get("publication", "PRJEB106907" if s == AK else "PRJEB107193"),
            observed_sites=row["called_active"],
            tv_sites=row["called_tv_active"],
        )

    def obs(s):
        return people[s]["observed"]

    arms = set()
    registered = {obs(s).removesuffix("_clean") for s in people}
    for line in files["registry/context/merged/pedigrees.jsonl"].read_text().splitlines():
        r = json.loads(line)
        if {r.get("a"), r.get("b")} <= registered:
            assert r["kind"] != "hold", r
            if r.get("evidence") == "parent_child":
                arms.add(frozenset(x.split(".")[0] for x in (r["a"], r["b"])))
    assert arms == set(map(frozenset, PC)), arms
    write(OUT / "people.tsv", list(people.values()))
    targets = [dict(a=obs(s), b=obs(AK)) for s in people if s != AK]
    write(WORK / "pairs.tsv", targets + [dict(a=obs(a), b=obs(b)) for a, b in PC])
    calls = []
    for r in read(files["followup/stage5b_followup_ancibd_raw2m_audit.tsv"]):
        if (
            r["id1"] != AK
            or r["id2"] not in ids
            or float(r["length_cm"]) < 8
            or r["passes_qc"] != "1"
        ):
            continue
        pid = r["id2"].split(".")[0]
        hi = min(float(r["gp99_1"]), float(r["gp99_2"])) >= 0.7
        strict = hi and max(float(r["raw2m_ratio"]), float(r["raw2m_tv_ratio"])) <= 0.78
        calls.append(
            dict(
                person=pid,
                ch=int(r["ch"]),
                start=int(r["start_bp"]),
                end=int(r["end_bp"]),
                cm=r["length_cm"],
                gp99=r["gp99_2"],
                all_ratio=r["raw2m_ratio"],
                tv_ratio=r["raw2m_tv_ratio"],
                quality=int(hi),
                strict=int(strict),
            )
        )
    (third,) = [
        r
        for r in read(files["medieval/ancibd_segments.tsv"])
        if r["ch"] == "22" and {r["iid1"], r["iid2"]} == {"I13867.AG", "I13870.AG"}
    ]
    bounds = [(int(third["start_bp"]), int(third["end_bp"]))] + [
        (x["start"], x["end"]) for x in calls if x["ch"] == 22 and x["person"] in TRIO
    ]
    assert len(bounds) == 3 and CORE[1:] == (max(a for a, b in bounds), min(b for a, b in bounds))
    write(OUT / "prior.tsv", calls)
    print(len(calls), "prior focal calls,", sum(r["strict"] for r in calls), "strict")


def windows():
    yield "core22", TRIO, CORE
    yield "control10", POSITIVE, (10, 79258451, 92472343)
    for r in read(OUT / "prior.tsv"):
        if int(r["strict"]) or (r["person"] in TRIO and r["ch"] == "22"):
            yield (
                r["person"] + "_" + r["ch"],
                (AK, r["person"]),
                tuple(int(r[k]) for k in ("ch", "start", "end")),
            )


if __name__ == "__main__":
    prepare()
