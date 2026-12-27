#!/usr/bin/env python3
"""Read-only verification of compact study results. Requires Python 3.11 or newer."""
from collections import Counter
from pathlib import Path
import json
import math
import re

from sources import RUNS, ORIGINAL, sha, HESI, ERF, GR21, CAT, SYR
from roster import rows, S22, SOURCE, MANIFEST
from provenance import PREVIOUS, OUT, local_files, shared_files
from summarize import extensions, pairs, group

EXPECTED = {
    "1q": (1,244266817,245490691,[(HESI,ERF),(SYR,ERF),(HESI,SYR)]),
    "1q_full": (1,243686913,245647361,[(HESI,ERF)]),
    "2p": (2,7646362,9324811,[(HESI,ERF)]),
    "2q": (2,236209397,240114137,[(HESI,CAT)]),
    "2q_core": (2,236979552,239463148,[(HESI,GR21),(HESI,CAT),(CAT,GR21)])}
TESTS = {(w,a,b) for w,(_,_,_,ps) in EXPECTED.items() for a,b in ps}
PARTS = {"left","core","right"}
TRIMS = {"standard","strict"}


def tab(name,n):
    data = rows(OUT/(name+".tsv"))
    assert len(data)==n,(name,len(data),n)
    assert all(v and v.lower() not in ("inf","nan","-inf") for r in data for v in r.values()),name
    return data


def same(name,reconstructed):
    values = [{k:str(v) for k,v in row.items()} for row in reconstructed]
    assert tab(name,len(values))==values,name


def inputs():
    manifest = rows(OUT/"inputs.tsv")
    entries = {(s["source"],s["file"]):s for s in manifest}
    assert len(entries)==len(manifest)
    for row in manifest:
        assert re.fullmatch("[0-9a-f]{64}",row["sha256"]) and int(row["size"])>0
        assert "/" not in row["file"] and not row["source"].startswith("/")
    for source,path in [*local_files(),*shared_files()]:
        if not path.exists() and source in {"Levantine runs","Genetic Kinship"}:
            continue  # The standalone checkout need not include the two companion repositories.
        record = entries[source,path.name]
        assert sha(path)==record["sha256"] and path.stat().st_size==int(record["size"]),path
    prior = {s["filename"]:s["sha256"] for s in rows(PREVIOUS/"outputs/inputs.tsv")}
    for source,file in entries:
        if file in prior and not file.startswith("ch22."):
            assert entries[source,file]["sha256"]==prior[file],file
    western = rows(MANIFEST.parent/"outputs/inputs.tsv")
    for who,(run,study,kind,n,md5) in RUNS.items():
        if (study+"/"+run,run+"."+kind) not in entries:
            kind = "bam"
            n,md5 = ORIGINAL[who]
        record = entries[study+"/"+run,run+"."+kind]
        assert int(record["size"])==n and record["md5"]==md5 and run in record["url"]
        assert ("read counts",who+".npz") in entries and ("count metadata",who+".json") in entries
        if who in (SYR,HESI) and SOURCE.exists():
            assert record["sha256"]==next(r["sha256"] for r in rows(SOURCE) if r["run_accession"]==run)
        if who==CAT or kind=="bam":
            assert record["sha256"]==next(r["sha256"] for r in western if run in r["public_dataset"])
    for c in (1,2,4):
        for kind in ("medieval imputed","Levant imputed","ERP114192 ERR3210452 imputed"):
            assert (kind,f"ch{c}.h5") in entries
        assert ("1000 Genomes GRCh37",f"ALL.chr{c}.biallelic_snps.bcf") in entries
    unused, = tab("excluded_input",1)
    assert unused["sample"]==ERF and unused["file"]=="ERR16136697.sra"
    assert unused["md5"]==RUNS[ERF][-1] and unused["replacement_sha256"]==entries[
        unused["accession"],unused["replacement"]]["sha256"]
    print("PASS input identity and provenance",len(entries))


def context():
    people = tab("samples",35)
    ids = {s["sample"] for s in people}
    assert len(ids)==35 and all(s["build"]=="GRCh37" for s in people)
    west = {s["sample"] for s in people if s["role"]=="western"}
    assert len(west)==27 and "I14852.AG" not in west
    assert all(float(s["gp99"])>=.7 for s in people if s["sample"] in west)
    segments = rows(S22/"stage1_levant_mj35_segments.tsv")
    for name,(c,lo,hi,ps) in EXPECTED.items():
        if name=="1q":
            source = (HESI,"SB605.SG")
        else:
            source = ps[0]
        assert any((r["levant_id"],r["mj_id"])==source and int(r["chrom"])==c
                   and int(r["start_bp"])<=lo and int(r["end_bp"])>=hi for r in segments)
    rec = tab("recurrence",54)
    for threshold in (150,220):
        selection = [s for s in rec if int(s["markers_per_cm"])==threshold]
        assert {s["western"] for s in selection}==west
        for r in selection:
            actual = [int(s["chrom"]) for s in segments if s["levant_id"]==HESI
                      and s["mj_id"]==r["western"] and s["mj_is_replicate"]=="0"
                      and s["euchromatic_clean"]==s["both_high_cov"]=="1"
                      and float(s["length_cm"])>=4 and float(s["snps_per_cm"])>=threshold]
            assert (len(actual),len(set(actual)))==(int(r["segments"]),int(r["n_chrom"]))
            assert (",".join(map(str,sorted(set(actual)))) or "none")==r["chromosomes"]
        repeated = {r["western"] for r in selection if int(r["n_chrom"])>=2}
        assert len(repeated)==(6 if threshold==150 else 1)
        assert (ERF in repeated)==(threshold==150)
    prev = PREVIOUS/"outputs"
    qc = json.loads((prev/"stage3_si45_qc.json").read_text())
    assert qc["raw_sidon9_identity_rank"][0]["conc_tv"]=="0.93126"
    assert qc["aadr_gp99_hom_tv_conc"]==.999548
    rates = rows(prev/"stage3d_si45_highcov_rates.tsv")
    assert [(r["n_inds"],r["segs_ge6cm_220"]) for r in rates if r["stratum"]=="All_MJ_34"]==[("27","0"),("7","3")]
    assert next(r["cm_per_pair_ge220"] for r in rows(prev/"stage3b_si45_stratum_rates.tsv")
                if r["stratum"]=="CEU")=="1.328"
    assert Counter(s["event_label"] for s in rows(prev/"stage3d_si45_chr9_phase_review.tsv"))=={
        "unresolved":4,"background_subgroup":2}
    print("PASS 35-person roster, paired chromosome counts and Sidon review")
    return ids


def check_panel(ids):
    grid = {(r["window"],r["part"]):r for r in tab("grid",17)}
    for name,(c,lo,hi,_) in EXPECTED.items():
        left,core,right = [grid[name,p] for p in ("left","core","right")]
        assert tuple(int(core[k]) for k in ("chrom","start","end"))==(c,lo,hi)
        assert int(left["end"])+1==lo and int(right["start"])-1==hi
        for r in left,right:
            assert abs(float(r["end_cm"])-float(r["start_cm"])-2)<1e-6
    for r in grid.values():
        assert 0<int(r["raw_same"])+int(r["raw_swap"])<=int(r["n_grid"])
        for ref in ("all","eur"):
            assert int(r[ref+"_same"])+int(r[ref+"_swap"])==int(r["n_grid"])
    expected = {(w,a,b,third,p) for w,a,b in TESTS for third in (ids-{a,b})|{"-"} for p in PARTS}
    keys = "window a b third part"
    checks = group("copy_checks",keys)
    tags = group("panel_tags",keys)
    assert len(checks)==len(expected)+2 and set(checks)==set(tags)
    assert expected=={k for k in checks if k[0] in EXPECTED}
    for k,records in checks.items():
        assert len(records)==4 and len(tags[k])==1
        assert {(r["ref"],r["markers"]) for r in records}=={("all","ts"),("all","tv"),("eur","ts"),("eur","tv")}
        for s in records:
            if int(s["n"]):
                assert abs(float(s["shared_log_ratio"])-float(s["other_log_ratio"])-float(s["difference"]))<2e-7
            assert int(s["min_n"])<=int(s["n"])
        t = tags[k][0]
        mm = list(map(int,t["mismatch"].split(",")))
        size = 2 if t["third"]=="-" else 3
        assert len(mm)==2**size and min(mm)==int(t["min_mm"])
        best = format(mm.index(min(mm)),f"0{size}b") if mm.count(min(mm))==1 else "tie"
        assert best==t["best"]
        assert int(t["rare_tv_shared"])<=int(t["rare_tv_n"])<=int(t["rare_n"])<=int(t["observed"])
        assert int(t["rare_tv_shared"])<=int(t["rare_shared"])<=int(t["rare_n"])
    for r in tab("control_bounds",12):
        expected = {"positive":(3369,117),"opposite":(1707,117),"original_overlap":(2602,0)}
        assert (int(r["high_gp"]),int(r["conflicts"]))==expected[r["control"]]
        if r["control"]!="positive":
            assert (float(r["difference"])>0)==(r["control"]=="original_overlap")
    print("PASS disjoint flanks, exact controls, raw comparisons and imputed assignments")



def check_sequence():
    from statistics import median

    tests = tab("read_tests",72)
    assert {(r["window"],r["a"],r["b"]) for r in tests}==TESTS
    previous = rows(PREVIOUS/"outputs/stage1b_offpanel_pair_tests.tsv")
    for r in tab("mask_replay",16):
        if r["mask"]=="study23":
            if r["trim"]=="strict" and r["ref"]=="all":
                continue
            old = next(s for s in previous if s["pair"]==HESI+"x"+ERF and
                       s["subset"]=="off_panel_"+r["markers"] and s["af_panel"]==r["ref"].upper()
                       and s["trim_mode"]==("std_trim" if r["trim"]=="standard" else "strict_7bp"))
            assert old["n_sites"]==r["n_sites"] and abs(float(old["llr"])-float(r["llr"]))<=.00051
        else:
            new = next(s for s in tests if s["window"]=="1q" and s["a"]==HESI and s["b"]==ERF
                       and all(r[k]==s[k] for k in ("ref","markers","trim")))
            assert all(r[k]==new[k] for k in r if k!="mask")
    qc = {}
    depths = tab("depth",80)
    for r in tab("identity",16):
        k = r["person"],r["region"],r["trim"]
        assert k not in qc
        detail = [s for s in depths if (s["person"],s["region"],s["trim"])==k]
        assert [int(s["min_depth"]) for s in detail]==[1,2,3,4,5]
        n,kmatch = int(r["pure_dp3"]),int(r["matches"])
        assert (n,kmatch)==(int(detail[2]["n"]),int(detail[2]["matches"]))
        assert [int(s["n"]) for s in detail]==sorted([int(s["n"]) for s in detail],reverse=True)
        assert 0<=kmatch<=n and int(r["passes"])==int(n>=100 and 100*kmatch>=99*n)
        qc[k] = int(r["passes"])
    controls = group("read_controls","window a b trim markers ref")
    assert len(controls)==72
    for r in tests:
        w,a,b,t,m,p = key = tuple(r[k] for k in ("window","a","b","trim","markers","ref"))
        assert t in TRIMS and m in ("all","tv") and p in ("all","eur")
        reg = "1" if w.startswith("1") else w[:2]
        assert int(r["identity_ok"])==qc[a,reg,t]*qc[b,reg,t]
        c,lo,hi,_ = EXPECTED[w]
        comparison = controls[key]
        assert len(comparison)==12
        intervals = sorted((int(s["start"]),int(s["end"])) for s in comparison)
        for i,(start,end) in enumerate(intervals):
            assert end-start==hi-lo and (not i or intervals[i-1][1]<start)
            assert all(ch!=c or left>end or right<start for ch,left,right,_ in EXPECTED.values())
        assert min(min(abs(start-hi),abs(end-lo)) for start,end in intervals)==2000001
        valid = [v for v in comparison if int(v["n"])>0]
        assert int(r["n_controls"])==len(valid)
        if valid and int(r["n_sites"]):
            assert abs(float(r["median_mismatch"])-median(float(s["mm"]) for s in valid))<1e-8
            assert int(r["rank"])==1+sum(float(s["llr"])>=float(r["llr"]) for s in valid)
    for r in tests+tab("read_boundaries",168):
        for k in ("p_bg","sens","p_ibd1_le"):
            if int(r["n_sites"]):
                probability = float(r[k])
                assert 0<=probability<=1 and abs(probability*4096-round(probability*4096))<.00001
        if r.get("part")=="Syria_overlap":
            assert r["window"]=="1q" and (r["start"],r["end"])==("243686913","245022553")
    for r in tab("sequence_tags",108):
        assert r["part"] in PARTS
        vals = [int(r[k]) for k in ("both_without_major","minor_both","minor_either","callable_rare","grid_rare")]
        assert vals==sorted(vals)
    print("PASS raw site concordance, 72 target scores, 864 controls, 168 supplementary comparisons")


def rare_sites():
    sites = tab("shared_sites",12)
    assert {int(r["bp"]) for r in sites}=={238361101,239729732}
    assert all(r["tv"]=="0" and 0<float(r["worldwide"])<=.05 for r in sites)
    for r in tab("sequence_tags",108):
        match = [s for s in sites if all(r[k]==s[k] for k in ("a","b","window","trim","part"))
                 and (r["markers"]=="all" or s["tv"]=="1")]
        assert len(match)==int(r["minor_both"])
    for r in tab("modern_tags",2):
        assert int(r["copies"])==2*int(r["people"])
        assert int(r["both_same_copy"])==(0 if r["ref"]=="eur" else 5)
        for field,position in [("T_239729732","239729732"),("A_238361101","238361101")]:
            field_af = "worldwide" if r["ref"]=="all" else "eur_clipped"
            measured = float(next(s[field_af] for s in sites if s["bp"]==position))
            assert abs(measured-int(r[field])/int(r["copies"]))<1e-7
    sensitivity = tab("site_sensitivity",48)
    for s in sensitivity:
        if int(s["n_removed"])==0:
            assert s["original"]==s["without"]
    flank = [s for s in sensitivity if s["a"]==HESI and s["b"]==GR21
             and s["part"]=="right" and s["trim"]=="standard"]
    assert len(flank)==2 and all(float(s["original"])>0>float(s["without"]) for s in flank)
    print("PASS two distinct rare transitions, reference counts and removal sensitivity")


def decisions():
    ext = extensions()
    assert len(ext)==612 and sum(e["core_pass"] for e in ext)==2
    assert all(e["window"]=="2q_core" and e["b"]==GR21 and e["a"]==HESI
               and e["third"]=="-" for e in ext if e["core_pass"])
    assert not any(e["eligible"] or e["rare_both"] or e["flank_pass"] for e in ext)
    assert not any(e["control_ok"] for e in ext if e["third"]!="-")
    same("extensions",ext)
    summary = pairs(ext)
    assert len(summary)==9 and all(r["direction"]=="undetermined" for r in summary)
    assert {r["window"] for r in summary if r["primary_screen"]}=={"1q","1q_full"}
    assert sum(r["primary_screen"] for r in summary)==3
    assert [(r["a"],r["b"]) for r in summary if r["read_support"]]==[(HESI,SYR)]
    same("pair_summary",summary)
    print("PASS registered decisions. Local sequence support",sum(r["read_support"] for r in summary),
          "of 9 overlapping tests. No extension or directional assignment.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization so checks remain active")
    inputs()
    check_panel(context())
    check_sequence()
    rare_sites()
    decisions()
