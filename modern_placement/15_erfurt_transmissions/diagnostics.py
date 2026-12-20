"""Post-selection checks. Keep the assay rows nested within the same woman."""
import numpy as np
from sources import HERE, SON, MOM, SIS, PANEL, PEERS, TARGET, BP, read, require
from transmissions import CUTS, transmission
from comparison import MODES, spans, votes, contrast


def agreement(x,d,split,tables):
    # Check order by exact identity of the three focal common genotype rows.
    rows=read(HERE/"outputs/assays.tsv")
    ag,tw,combined=[r["sample"] for r in rows]
    with np.load(split) as z:
        ids=list(z["genetic_id"])
        g=z["aut_geno"]
        require(g.shape==(50,len(x["bp"])) and combined==TARGET,"50-row map")
        for name in (SON,MOM,SIS,TARGET):
            require(np.array_equal(x["direct"][name],g[ids.index(name)]),("genotype row",name))
        for name in (ag,tw,combined):
            i=ids.index(name)
            require(z["indiv_id"][i]=="I13863" and z["sex"][i]=="F",name)
    keep=x["ch"]==11
    bp,tv=x["bp"][keep],x["tv"][keep]
    zone=(bp>=BP[0])&(bp<=BP[1])
    other=zone&~np.isin(bp,d["bp"])
    child,mother=x["direct"][SON][keep],x["direct"][MOM][keep]
    obs={n:g[ids.index(n)][keep] for n in (ag,tw,combined)}
    obs.update({n:x["direct"][n][keep] for n in PEERS})
    for name,o in obs.items():
        usable=(child<3)&(mother<3)&(o<3)
        require(all(np.isin(a[usable],(0,2)).all() for a in (child,mother,o)),"direct alleles")
        for label,mask in (("whole",zone),("elsewhere",~zone),("outside_grid",other)):
            for group,sub in (("all",mask),("tv",mask&tv)):
                joint=sub&usable
                split_call=joint&(child!=mother)
                tables["direct_triples"].append(dict(sample=name,span=label,sites=group,
                    joint=joint.sum(),discordant=split_call.sum(),boy=(split_call&(o==child)).sum(),
                    mother=(split_call&(o==mother)).sum()))
    ix=np.searchsorted(bp,d["bp"])
    require(np.array_equal(bp[ix],d["bp"]),"split map")
    def orient(o):
        return np.where((o<3)&d["normal"],2-o.astype(int),o)
    calls={name:orient(o[ix]) for name,o in obs.items()}
    require(np.array_equal(calls[combined],d["obs"][TARGET]),"direct polarity")
    state,mat,pat=transmission(d["dose"][SON],d["dose"][MOM],"mother")
    case=zone[ix]&d["keep"]&(state==3)
    distinct=case&(d["prob"][SON]>=.99)&(d["prob"][MOM]>=.99)
    witness=(d["obs"][SON]==2*pat)&(d["obs"][MOM]==2*mat)
    for name in (ag,tw,combined):
        target=calls[name]
        o=np.where(target<3,target//2,-1)
        ref=np.array([np.where(calls[p]<3,calls[p]//2,-1) for p in PEERS])
        overlap=(calls[ag]<3)&(calls[tw]<3)
        for label,part in (("all_calls",distinct),("overlap",distinct&overlap),
                           ("outside_overlap",distinct&~overlap),("witness",distinct&witness)):
            for group,sub in (("all",part),("tv",part&d["tv"])):
                tables["captures"].append(dict(sample=name,span=label,sites=group,
                    raw_maternal=(sub&(o==mat)).sum(),raw_paternal=(sub&(o==pat)).sum(),
                    **contrast(o,ref,sub,mat)))
    for cut in CUTS:
        usable=case&(d["prob"][SON]>=cut)&(d["prob"][MOM]>=cut)&(d["prob"][TARGET]>=cut)
        conflicts=usable&(d["dose"][TARGET]==2*mat)
        for mask,label in ((conflicts,"all"),(conflicts&d["tv"],"tv")):
            row=dict(gp=cut,sites=label,opposes_father=mask.sum(),
                     start_bp=int(d["bp"][mask].min()) if mask.any() else "NA",
                     end_bp=int(d["bp"][mask].max()) if mask.any() else "NA")
            for tag,name in (("ag",ag),("tw",tw),("combined",combined)):
                row[tag+"_called"]=(mask&(calls[name]<3)).sum()
                row[tag+"_maternal"]=(mask&(calls[name]==2*mat)).sum()
            tables["conflicts"].append(row)


def rotate(d,tables):
    state,mat,pat=transmission(d["dose"][SON],d["dose"][MOM],"mother")
    case=(d["bp"]>=BP[0])&(d["bp"]<=BP[1])&d["keep"]&(state==3)
    for j,p in enumerate(PANEL):
        others=[n for n in PANEL if n!=p]
        for cut in CUTS:
            mask=case&(d["prob"][SON]>=cut)&(d["prob"][MOM]>=cut)
            for mode in MODES:
                obs,_=votes(d,mode,[p,*others],cut)
                checks=[("all",mask),("tv",mask&d["tv"])]
                if cut==.99:
                    checks.extend((k,mask&sub) for k,sub in spans(d)
                                  if k.startswith("omit_") or k in ("left","right"))
                for tag,sub in checks:
                    tables["rotations"].append(dict(sample=p,gp=cut,mode=mode,check=tag,
                        **contrast(obs[0],obs[1:],sub,mat)))
                if cut==.99:
                    for i,id_ in enumerate(others):
                        tables["rotations"].append(dict(sample=p,gp=cut,mode=mode,check="drop_"+id_,
                            **contrast(obs[0],np.delete(obs[1:],i,axis=0),mask,mat)))


def diagnostics(x,d,split,tables):
    agreement(x,d,split,tables)
    rotate(d,tables)
