"""Verify public releases, stream the selected TGENO rows and align the modern array."""
from collections import Counter
import argparse
from hashlib import sha256
import subprocess
import sys
from panel import (ANCIENT, CHECK, CONTROL, DONORS, EAST, FIT, JEWS, KH, NEIGHBORS,
                   ORIG, OUT, WORK, Path, freq, np, read, save)

sys.path.insert(0, str(WORK))
from prepare import markers, unpack

AADR = "AADR v66.p1 GRCh37, doi:10.7910/DVN/FFIDCW"
BEHAR = "Behar et al. 2013 khazar3, Estonian Biocentre"
records = []


def check(path, source, required=None):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<22),b""):
            h.update(block)
    if required:
        assert h.hexdigest()==required, path.name
    records.append(dict(source=path.name, accession=source, size_bytes=path.stat().st_size, sha256=h.hexdigest()))
    return path


def select(ind, anno):
    old = read(WORK/"roster.tsv")
    fixed = {x["genetic_id"]:x for x in old}
    labels = {k:ORIG.get(x["group"],x["group"]) for k,x in fixed.items()}
    labels.update({"SB605.SG":"Norwich","SB676.SG":"Norwich","SB696.SG":"Norwich_QC"})
    idx = {k:(i,g) for i,(k,sex,g) in enumerate(l.split() for l in ind.open())}
    a = {r[0]:[x.strip('"') for x in r] for l in anno.open()
         if (r:=l.rstrip("\n").split("\t"))[0] in idx}
    modern = set(FIT+CHECK+CONTROL+EAST+["Russian","Basque","TSI","Druze"]) - set(labels.values())
    for name,(groups,tech) in list(ANCIENT.items()) + [(g,(g,"Shotgun.diploid")) for g in sorted(modern)]:
        candidates = []
        for k, r in a.items():
            if idx[k][1] not in groups.split() or r[21]!=tech or r[31]!="..":
                continue
            if name in modern:
                if r[12]!="present" or r[47] not in ("Pass","PROVISIONAL_PASS"):
                    continue
            else:
                if r[47]!="Pass" or not r[25].isdigit() or int(r[25])<80000:
                    continue
                if name in DONORS+["Tuscany"] and not 500<=int(r[10])<=1500:
                    continue
            candidates.append((-int(r[25]) if r[25].isdigit() else 0,k))
        persons = set()
        for _,k in sorted(candidates):
            if a[k][2] in persons:
                continue
            persons.add(a[k][2])
            labels[k] = name
            if len(persons)==(20 if name in modern else 12):
                break
        assert len(persons)>=2, (name,len(persons))
    rows = []
    for k,group in sorted(labels.items()):
        j, original = idx[k]
        r = a[k]
        assert r[47]==("Questionable" if k=="SB696.SG" else "Pass") or (
            r[12]=="present" and r[47]=="PROVISIONAL_PASS")
        dated = fixed[k]["dated"] if k in fixed else r[12]
        assert dated not in ("..","")
        if group=="Poland":
            assert "AD" in dated
        if group.startswith("Norwich"):
            assert "Norwich" in r[15] and "CE" in dated
        rows.append(dict(id=k, person=r[2], group=group, row=j, original=original,
                         date=dated, aadr_date=r[12], locality=r[15], assay=r[21], assessment=r[47],
                         warnings=r[48], damage=r[40], mt_match=r[39], angsd_x=r[42], hapcon_x=r[43],
                         family=r[31], restricted=fixed.get(k,{}).get("restricted_poland","NA"),
                         source=r[6], doi=r[7]))
    people = [r["person"] for r in rows if r["group"]!="paired_SG"]
    assert len(set(people))==len(people),Counter(people).most_common(5)
    print(Counter(labels.values()), flush=True)
    return rows, old, len(idx)


def stream(rows,old,n,sites,geno):
    width = (1243531+3)//4
    g = np.empty((len(rows),len(sites)),np.uint8)
    ix = {r["row"]:i for i,r in enumerate(rows)}
    with subprocess.Popen(["zstd","-dc",str(geno)],stdout=subprocess.PIPE,bufsize=1<<22) as p:
        header = p.stdout.read(48).split(b"\0")[0].split()
        assert header[:3]==[b"TGENO",str(n).encode(),b"1243531"],header
        for j in range(n):
            b = p.stdout.read(width)
            assert len(b)==width
            if j in ix:
                g[ix[j]] = unpack(np.frombuffer(b,dtype=np.uint8),sites["i"])
        assert not p.stdout.read(1) and p.wait()==0
    ids = [r["id"] for r in rows]
    digest = sha256()
    for row in old:
        digest.update(g[ids.index(row["genetic_id"])])
    assert digest.hexdigest()=="929328a973480af588bcf748c4bd4a0f5306331c99ccd8cf647740da0ecde175"
    for r,x in zip(rows,g):
        r.update(sites=int((x<3).sum()), transversions=int(((x<3)&sites["tv"]).sum()))
    save("aadr",rows)
    np.save(WORK/"aadr.npy",g)
    return g


def tarrega(path,sites):
    rows, values = [], []
    with np.load(path,allow_pickle=True) as z:
        ids = z["individuals"].tolist()
        for field in ("merged_geno","cap_geno"):
            g = z[field]
            for r in read(WORK/"burials.tsv"):
                k = r["person"]
                x = g[ids.index(k)]
                group = "Tarrega_"+("West" if r["group"]=="western" else "Iberian")
                if field=="merged_geno":
                    assert (x<3).sum()==int(r["sites"])
                else:
                    group += "_capture"
                    k += "_capture"
                values.append(x)
                rows.append(dict(id=k,person=r["person"],group=group,year_ce=r["year_ce"],
                                 grave=r["grave"],assay=field,ct_first_pct=r["first_base_ct_pct"],
                                 sites=int((x<3).sum()),transversions=int(((x<3)&sites["tv"]).sum())))
    save("tarrega",rows)
    np.save(WORK/"tarrega.npy",np.stack(values))


def modern(shared,snp,sites,g,rows):
    prefix = "khazar3_1-22_maf0.01mind0.035geno0.005."
    people = {r["orig_id"]:r["fine_pop"] for r in read(shared/"khazar3_public_samples.tsv")}
    fam = [x.split()[1] for x in (shared/(prefix+"fam")).open()]
    chosen = []
    for i,k in enumerate(fam):
        pop = people.get(k)
        target = KH.get(pop)
        if pop=="Ashkenazy_Jews" and k.endswith(("w","e")):
            target = "Ashkenazi_"+k[-1].upper()
        if pop=="Sephardic_Jews" and k.endswith("tur"):
            target = "Turkey_J"
        if target:
            chosen.append(dict(id="KH"+str(i),row=i,group=target,original=pop))
    counts = Counter(x["group"] for x in chosen)
    print(counts,flush=True)
    assert set(JEWS+NEIGHBORS)<=set(counts) and counts["Ashkenazi_E"]==counts["Ashkenazi_W"]==9
    bim = [line.split() for line in (shared/(prefix+"bim")).open()]
    loc = {}
    for i,(ch,rs,m,bp,a,b) in enumerate(bim):
        pos = (int(ch),int(bp))
        loc[pos] = (i,a+b) if pos not in loc else None
    comp = str.maketrans("ATCG","TAGC")
    matched = []
    j=0
    for i,line in enumerate(snp.open()):
        if j==len(sites):
            break
        if i!=sites["i"][j]:
            continue
        _,ch,_,bp,a,b = line.split()
        x = loc.get((int(ch),int(bp)))
        if x:
            h,pair=x
            if pair in (a+b,(a+b).translate(comp)):
                matched.append((j,h,False))
            elif pair in (b+a,(b+a).translate(comp)):
                matched.append((j,h,True))
        j+=1
    sel, ix, flip = map(np.array, zip(*matched))
    with (shared/(prefix+"bed")).open("rb") as f:
        assert f.read(3)==bytes((108,27,1))
        packed = np.fromfile(f,np.uint8).reshape(len(bim),(len(fam)+3)//4)[ix]
    sample = np.array([r["row"] for r in chosen])
    code = (packed[:,sample//4] >> ((2*(sample%4)).astype(np.uint8))) & 3
    x = np.array([2,3,1,0],np.uint8)[code.T]
    x[:,flip] = np.array([2,1,0,3],np.uint8)[x[:,flip]]
    qc = []
    for group,other in [("French","FR_control"),("Han","CN_control")]:
        u = freq(g[[r["group"]==group for r in rows]])[sel]
        v = freq(x[[r["group"]==other for r in chosen]])
        good = np.isfinite(u+v)
        r = np.corrcoef(u[good],v[good])[0,1]
        print(group,sel.size,r,flush=True)
        assert r>.95
        qc.append(dict(group=group,aligned=len(sel),usable=good.sum(),tv=sites["tv"][sel].sum(),
                       flipped=flip.sum(),frequency_r=r))
    save("alignment",qc)
    save("modern",chosen)
    np.save(WORK/"modern.npy",x)
    return sel


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("shared", type=Path, help="Public AADR SNP file, Behar panel and aadr_cache/")
    shared = ap.parse_args().shared
    expected = {r["input_id"]:r["sha256"] for r in read(WORK/"inputs.tsv")}
    for k,source in [("inputs.tsv","Medieval Tsarfat study 2"),("roster.tsv","Erfurt study 2"),
                     ("burials.tsv","Tàrrega study 1"),("prepare.py","Erfurt study 2"),("tables.py","Erfurt study 2")]:
        check(WORK/k,source)
    def verify(file, key, source=AADR):
        return check(file, source, expected[key])
    snp = verify(next(shared.glob("*PUB.snp")),"AADR_v66p1_2M_snp_manifest")
    ind = verify(next(WORK.glob("*PUB.ind")),"AADR_v66p1_2M_ind")
    anno = verify(next(WORK.glob("*PUB.anno")),"AADR_v66p1_1240K_anno")
    geno = verify(WORK/"2M.geno.zst","AADR_v66p1_2M_geno_zst")
    roq = verify(shared/"aadr_cache/roquetes_11_called.npz","PRJEB107193_tarrega_11_called_npz","PRJEB107193")
    for suffix in ("bed","fam","bim"):
        verify(next(shared.glob("khazar3*."+suffix)), "Behar2013_khazar3_plink_"+suffix,BEHAR)
    verify(shared/"khazar3_public_samples.tsv","Behar2013_public_sample_map",BEHAR)
    rows, old, n = select(ind,anno)
    sites,block = markers(snp)
    assert sha256(sites.tobytes()).hexdigest()=="869cd22a953be9a1576cedf5c48152b9316a32eb10d55fc539bcde0cdb428dba"
    g = stream(rows,old,n,sites,geno)
    tarrega(roq,sites)
    sel = modern(shared,snp,sites,g,rows)
    np.savez(WORK/"grid.npz",array=sel,block=block,tv=sites["tv"])
    for k in ["aadr.npy","tarrega.npy","modern.npy","grid.npz"]:
        check(WORK/k,"study extract")
    save("inputs",records)


if __name__=="__main__":
    main()
