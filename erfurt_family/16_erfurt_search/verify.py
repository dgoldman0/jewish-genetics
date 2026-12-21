"""Compact audit of the saved results. No genotype files or numerical packages needed."""
import argparse
from collections import Counter
import math
from stage import (design_sha, BASE, FAMILY, GRAVE, HERE, MODES, MOM, OUT, PANEL, SON, assemble,
                   read, require, sha)
from summarize import SUMMARIES, collection, inventory, table


def close(x,y):
    return math.isclose(float(x),float(y),abs_tol=2e-7)


def inputs():
    require(design_sha()=="9dc879ae6fd69cacbf8386a9ea540d344a89e7c84812cff636589456a45772b6"
            and sha(OUT/"inputs.tsv")=="fb9c70776a8a104002606207c52bdeae8ad52fbe548020ec9ed4b0d95acf6936",
            "registered design and manifest")
    inv = {r["key"]:r for r in table("inputs")}
    require(len(inv)==76 and inv["panel"]["sha256"]==PANEL and inv["prior"]["accession"]==BASE,
            "pinned inputs")
    require(sha(OUT/"files.tsv")=="fb11658b3a1a96c9c3d9e54806815a7152eb997013c1477917b9a57c6551acf7"
            and list(inventory())==table("files"), "result inventory")
    for key,func in SUMMARIES.items():
        require([{k:str(v) for k,v in row.items()} for row in func()]==table(key),key)
    a = table("alignment")
    require([int(r["chrom"]) for r in a]==list(range(1,23)) and
            [sum(int(r[k]) for r in a) for k in ("resolved","distinct","unmasked")]==[432709,39080,427569],
            "parental coverage")
    h = table("historical")
    require(len(h)==len({r["master"] for r in h})==507 and sum("jewish" in r["networks"] for r in h)==379
            and sum(r["exclude"]!="none" for r in h)==8 and all(r["build"]=="GRCh37" and
                (r["exclude"]=="none" or r["networks"]=="pacific") for r in h), "roster")
    require(all(float(r["value"])>(.90 if r["check"]=="correlation" else .975)
                for r in table("polarity")), "allele coding")


def scan():
    g,local,opp = table("genome"),table("passes"),table("opportunities")
    def key(r):
        return r["mode"],r["id"],r["side"]
    people = {(r["mode"],r["id"]) for r in g}
    require(Counter(m for m,p in people)==Counter(dict(zip(MODES,[497,24,1449,467]))) and
            len({p for m,p in people})==2413 and len(g)==len(opp)==2*len(people) and
            set(map(key,g))==set(map(key,opp))==
            {(m,p,s) for m,p in people for s in ("father","mother")}, "both parents")
    freq = Counter(map(key,local))
    for r in opp:
        require(0<=freq[key(r)]==int(r["passing"])<=int(r["evaluable"])<=813, "window counts")
    for r in local:
        require(all(int(r[tag+"n"])>=25 and int(r[tag+"tv"])>=5 and float(r[tag+"z"])>=2.5
                    and float(r[tag+"ztv"])>0 for tag in ("left_","right_")) and
                close(r["score"],min(float(r[k]) for k in ("left_z","right_z"))), "local gate")
    for r in g:
        require(int(r["n"])>=3000 and int(r["tv"])>=600 and
                close(r["score"],min(float(r["z"]),float(r["ztv"]))), "whole genome")
    for prefix in ("","common_"):
        for b in table(prefix+"background"):
            mode = b["mode"]
            genome = b["test"]=="genome"
            test = b["test"]+"_max"
            d = [r for r in table(prefix+"draws") if r["mode"]==mode]
            values = [float(r[test]) for r in d]
            require(len(values)==200 and float(b["observed"])==values[0] and
                    float(b["cutoff"])==sorted(values[1:])[189] and
                    int(b["exceedances"])==sum(x>=values[0] for x in values[1:]), "maxima")
            if prefix:
                continue
            rows = [r for r in (g if genome else local) if r["mode"]==mode and r["role"]=="search"]
            require(float(b["observed"])==max(float(r["score"]) for r in rows) and
                    all((float(r["score"])>float(b["cutoff"]))==bool(int(r["review"])) for r in rows)
                    and len({r["id"] for r in rows if int(r["review"])})==int(b["review_people"]),
                    "review decisions")
            if not genome:
                require(len({(r["id"],r["window"]) for r in rows})==int(d[0]["windows"]),"distinct windows")
    require(not any(r["id"] in (*FAMILY,GRAVE) for r in g+local if int(r["review"])),"controls")
    require(all(close(r["stored"],r["recounted"]) for r in table("score_check")), "independent scores")
    require(all(int(r["recovered_direction"])<=int(r["found"])<=int(r["eligible"])<=813
                for r in table("simulations")), "simulations")


def checks():
    def test(r):
        n,t,a,b = [int(r[k]) for k in ("in_n","in_tv","out_n","out_tv")]
        u,v,w,y = [float(r[k]) for k in ("in_diff","in_diff_tv","out_diff","out_diff_tv")]
        if min(n/30,t/6,a/300,b/60)<1 or not w or not y:
            return "sparse"
        return "pass" if u/n<.9*w/a-1e-13 and v/t<y/b-1e-13 else "fail"
    pairs = table("direct_tests")
    require(all(test(r)==r["result"] and r.get("archived","NA") in ("NA",r["result"])
                for r in pairs+table("boundary_pairs")), "direct tests")
    require(sum(r["archived"]!="NA" for r in pairs)==8,"original partitions")
    lookup = {(r["id"],r["source"],r["against"],r["partition"]):r["result"] for r in pairs}
    contrasts = {(r["id"],r["source"],r["mode"]):r for r in table("contrasts")}
    for r in contrasts.values():
        ex = [float(r[k]) for k in ("excess","tv_excess","left_excess","right_excess")]
        require(close(ex[0],ex[2]+ex[3]) and close(ex[0],int(r["father"])-float(r["expected"]))
                and close(ex[1],int(r["tv_father"])-float(r["tv_expected"])), "direction")
        d = "sparse" if int(r["n"])<30 or int(r["tv_n"])<6 else (
            "father" if min(ex)>1e-8 else "mother" if max(ex)<-1e-8 else "mixed")
        require(d==r["direction"], ("side",r["id"]))
    for r in table("historical_tests"):
        p,s = r["id"],r["source"]
        for who,prefix in ((SON,""),(MOM,"mother_")):
            for part in ("check","audit"):
                require(lookup[p,s,who,part]==r[prefix+part], "partition lookup")
        require((r["check"]==r["audit"]=="pass")==bool(int(r["both"])), "two checks")
        for mode in MODES[:2]:
            require(contrasts.get((p,s,mode),{}).get("direction","unavailable")==r[mode], "vote lookup")
        side = r["direct"] if r["direct"]==r["imputed"] and r["direct"] in ("father","mother") else "unresolved"
        require(side==r["concordant"], "agreement")
    for mode,expected in (("direct",[65,40,16,6]),("imputed",[57,0,10,0])):
        r = contrasts[GRAVE,"old_678",mode]
        require([int(r[k]) for k in ("raw_f","raw_m","tv_raw_f","tv_raw_m")]==expected and
                any(z["mode"]==mode and z["id"]==GRAVE and z["window"]=="W0508"
                    and z["side"]=="father" for z in table("passes")), "positive control")
    require(len(table("prior"))==44 and sum(r["status"]=="in_panel" for r in table("prior"))==35
            and len(table("entry_tests"))==17,"prior records")


def links():
    for name in ("boundary_votes","bray","common_span","modern_qc","linked"):
        for r in table(name):
            for prefix in (("historical_","modern_","joint_") if name=="linked" else ("",)):
                n,f,m,e,b,af,am = [int(r[prefix+k]) for k in (
                    "n","allow_f_only","allow_m_only","either","neither","against_f","against_m")]
                require(n==f+m+e+b and af==m+b and am==f+b,name)
    data = [r for r in table("linked") if r["markers"]=="all"]
    same = [r for r in data if all(int(r[k+"_against_f"])==0 and int(r[k+"_allow_f_only"])>0
                                    for k in ("historical","modern"))]
    require(len(data)==173 and {r["seed"] for r in same}=={"S14879","S14880"} and
            {r["ref"] for r in same}=={"jewish/06/440"} and
            {r[k] for k in ("first","second") for r in same}=={"B0014","B0019","B0210"},
            "overlapping public entries")
    require(all(min(int(r["first"]),int(r["second"]))==int(r["best"]) and
                int(r["best"])>=int(r["both"]) for r in table("strings")), "phase check")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources",action="store_true")
    parser.add_argument("--replay",nargs=3,metavar=("SCAN","DIAGNOSTICS","OVERLAPS"))
    args = parser.parse_args()
    if args.sources:
        require(assemble()[1]==table("inputs"),"source inventory")
        print("Verified the public Git objects, release and archived input digests.")
    if args.replay:
        collection(args.replay)
        print("All numerical products agree with this replay.")
    inputs()
    scan()
    checks()
    links()
    print("Verified both parental searches, matched controls, direct checks and network intersections.")
