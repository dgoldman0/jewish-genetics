"""Remove the common offset shared by all seven geographic contrasts."""
import numpy as np
from model import LABELS, load, save, draws, fit, jack


def blocks(mode):
    table = [r for r in load("blocks") if r["kind"]=="tv" or mode=="all"]
    codes,pos = np.unique([int(r["block"]) for r in table],return_inverse=True)
    counts = np.bincount(pos,weights=[int(r["sites"]) for r in table]).astype(int)
    b = np.zeros((len(codes),4,len(LABELS)))
    for k,key in enumerate(("target","P","H","J")):
        np.add.at(b[:,k,:],pos,[[float(r[key+"_"+c]) for c in LABELS] for r in table])
    return counts,b,codes


def centered():
    for mode in ("all","tv"):
        n,b,_ = blocks(mode)
        y,p,h,j = draws(n,b).transpose(1,0,2)
        for train in (6,5):
            row = dict(mode=mode,train=train)
            scores = []
            for name,d in (("europe",h),("extra",j)):
                r = fit(y,p,d,train)[2][:,9:]
                offset = np.mean(r,axis=1)
                err = np.sqrt(np.mean((r-offset[:,None])**2,axis=1))
                scores.append(err)
                row[name+"_offset"] = offset[0]
                row[name+"_fraction"] = offset[0]**2/np.mean(r[0]**2)
                row[name+"_error"] = err[0]
            gap = scores[1]-scores[0]
            se = np.linalg.norm(jack(n,gap))
            yield dict(**row,difference=gap[0],se=se,z=gap[0]/se)


if __name__=="__main__":
    save("centered",centered())
