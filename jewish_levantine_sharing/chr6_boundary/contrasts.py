"""Site-weighted mismatch counts and descriptive reference comparisons."""
import numpy as np
from region import out,START,END,EDGE_END,STEP,DISPUTED,TAGS,LOW,HIGH,R,T,E

A = EDGE_END
UNIT = 4*STEP
LABELS = {"syria":R,"combined":T,"erfurt":E,"wgs":T,"capture":T}


def intervals():
    q = [("prefix",START,A),("after",A+1,END),("erfurt",102609098,106350725),
         ("outer_left",LOW,START-1),("outer_right",END+1,HIGH),
         ("left",A-UNIT+1,A),("right",A+1,A+UNIT)]
    for j in range(-6,28):
        lo,hi = max(LOW,A+j*STEP+1),min(HIGH,A+(j+1)*STEP)
        if lo<=hi:
            q.append((f"bin{j}",lo,hi))
    return q


def rnd(x):
    return round(float(x),7) if np.isfinite(x) else "."


def measure(d,reads):
    windows = []
    pos = d["bp"]
    ref = d["proxy"].astype(float)
    excluded = np.isin(pos,DISPUTED+[int(r["bp"]) for r in TAGS])
    freq = {"eur":d["kg"][d["kg_eur"]].mean(0),"all":d["kg"].mean(0)}
    for k,t in enumerate((7,2)):
        for key,who in LABELS.items():
            x = reads[key][k]
            depth = x.sum(1)
            for name,lo,hi in intervals():
                for marker in ("all","tv"):
                    allowed = (pos>=lo)&(pos<=hi)&(ref<2)
                    if marker=="tv":
                        allowed &= d["tv"]
                    for selection in ("clean","inclusive"):
                        mask = allowed&(~excluded if selection=="clean" else True)
                        use = mask&(depth>0)
                        discord = x[use,1-ref[use].astype(int)]
                        observed = (discord/depth[use]).mean() if use.any() else np.nan
                        row = dict(library=key,sample=who,trim=t,markers=marker,selection=selection,
                                   window=name,lo=lo,hi=hi,available=mask.sum(),covered=use.sum(),
                                   calls=depth[use].sum(),mismatch_calls=discord.sum(),
                                   observed_pct=rnd(100*observed))
                        for group,q in freq.items():
                            expected = np.abs(q[use]-ref[use]).mean() if use.any() else np.nan
                            row[group+"_pct"]=rnd(100*expected)
                            row[group+"_gain"]=rnd(100*(expected-observed))
                        windows.append(row)
    out("windows",windows)


def paired(d,reads):
    pos = d["bp"]
    ref = d["proxy"].astype(float)
    excluded = np.isin(pos,DISPUTED+[int(r["bp"]) for r in TAGS])
    bin_id = (pos-A-1)//STEP
    area = (bin_id>=-4)&(bin_id<4)&(ref<2)
    runs = [("clean",area&~excluded),("inclusive",area),
            ("omit_prefix",area&((pos<START)|(pos>A))),
            ("outside_original_grid",area&~d["original"]&~excluded)]
    runs.extend((f"drop{i}",area&~excluded&(bin_id!=i)) for i in range(-4,4))
    rows,between = [],[]
    for group in ("eur","all"):
        z = d["kg"][d["kg_eur"]] if group=="eur" else d["kg"]
        freq = z.mean(0)
        for k,t in enumerate((7,2)):
            x = {key:v[k] for key,v in reads.items()}
            shared = (x["syria"].sum(1)>0)&(x["wgs"].sum(1)>0)
            assert np.array_equal(x["combined"].sum(1)>0,x["wgs"].sum(1)>0)
            for markers in ("all","tv"):
                mask = d["tv"] if markers=="tv" else np.ones(len(pos),bool)
                for analysis,use in runs:
                    if analysis.startswith("drop") and (group!="eur" or t!=7):
                        continue
                    for matched in (False,True):
                        if matched and analysis.startswith("drop"):
                            continue
                        changes = {}
                        for key,who in LABELS.items():
                            if (matched or analysis.startswith("drop")) and key not in ("syria","wgs","combined"):
                                continue
                            counts = x[key]
                            coverage = counts.sum(1)
                            observed = use&mask&(coverage>0)
                            if matched:
                                observed &= shared
                            row = dict(panel=group,trim=t,markers=markers,analysis=analysis,
                                       same_sites=int(matched),library=key,sample=who)
                            results = []
                            for side,select in (("left",pos<=A),("right",pos>A)):
                                i = np.flatnonzero(observed&select)
                                row[side+"_n"]=len(i)
                                row[side+"_tv"]=int(d["tv"][i].sum())
                                if not len(i):
                                    row[side+"_gain"]="."
                                    continue
                                # For a base coded a, mismatch is p if a = 0 and 1-p if a = 1.
                                p = counts[i,1]/coverage[i]
                                gain = 100*(freq[i]-p)/len(i)
                                at_b = float(gain@(1-2*ref[i]))
                                control = gain.sum()-2*z[:,i].astype(float)@gain
                                assert abs(control.mean()-100*((freq[i]-p)*(1-2*freq[i])).mean())<1e-6
                                row[side+"_gain"]=rnd(at_b)
                                results.append((at_b,control))
                            flags = all(row[s+"_n"]>=20 and row[s+"_tv"]>=5 for s in ("left","right"))
                            row["adequate"]=int(flags)
                            row.update(change=".",controls=len(z),at_least=".",control_median=".")
                            if len(results)==2:
                                delta = results[1][0]-results[0][0]
                                controls = results[1][1]-results[0][1]
                                changes[key] = delta,controls,flags
                                row.update(change=rnd(delta),at_least=(controls>=delta-1e-8).sum(),
                                           control_median=rnd(np.median(controls)))
                            rows.append(row)
                        for library in ("wgs","combined"):
                            if not {"syria",library}<=set(changes):
                                continue
                            a,b = changes["syria"],changes[library]
                            diff = a[0]-b[0]
                            empirical = a[1]-b[1]
                            between.append(dict(panel=group,trim=t,markers=markers,analysis=analysis,
                                                same_sites=int(matched),tarrega_library=library,
                                                syria=rnd(a[0]),tarrega=rnd(b[0]),
                                                difference=rnd(diff),controls=len(z),
                                                at_least=(empirical>=diff-1e-8).sum(),
                                                median=rnd(np.median(empirical)),adequate=int(a[2] and b[2])))
    out("contrasts",rows)
    out("difference",between)


def compare(d,reads):
    measure(d,reads)
    paired(d,reads)
