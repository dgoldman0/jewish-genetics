"""Random read differences at identical positions and direct standardization by both depths and distance."""
import numpy as np

from materials import check

ARM = ("primary","strict","far30","separate")
LEADS = ("first","best")
CATEGORIES = ("all","tv")
DEPTH = (1,2,5,9,14)
DISTANCE = (10,30,60)
CELLS = 6*6*4
BOTH = np.array([i//24>0 and (i//4)%6>0 for i in range(CELLS)])
SLICES = {"slice%02d"%(k+1):(49+k*.75,49+(k+1)*.75) for k in range(14)}


def rates(a,b,distance):
    """Sum differences over ordered pairs of reads without replacement within each individual."""
    a,b = a.astype("i8"),b.astype("i8")
    n,m = a.sum(1),b.sum(1)
    check(np.all((n>0)&(m>0)&(distance>0)), "Nonpanel coverage")
    cell = ((np.searchsorted(DEPTH,n)*6+np.searchsorted(DEPTH,m))*4+
            np.searchsorted(DISTANCE,distance))
    x,y = a[:,0]+a[:,2],b[:,0]+b[:,2]  # A or G
    den = n*m
    between = (den-(a*b).sum(1))/den
    tv = (x*(m-y)+(n-x)*y)/den

    def within(c,p,k):
        # Rows with k = 1 are never used in a within-person average.
        denom = np.maximum(1,k*(k-1))
        return (k*k-(c*c).sum(1))/denom, 2*p*(k-p)/denom

    same = (n>=2)&(m>=2)
    check(np.array_equal(same,BOTH[cell]) and np.all((tv>=0)&(tv<=between)&(between<=1)),"Differences")
    return cell,(between,tv,*within(a,x,n),*within(b,y,m))


def totals(profile,indices):
    cell,v = profile
    ix = cell[indices]
    return np.column_stack([np.bincount(ix,minlength=CELLS),
                            *(np.bincount(ix,weights=z[indices],minlength=CELLS) for z in v)])


def fmt(val):
    return "NA" if not np.isfinite(val) else "%.7f"%float(val)


def compare(focal,exterior,meta,both=True):
    """Apply each focal depth/distance mix to the exterior sites with the same strata."""
    eligible = BOTH if both else np.ones(CELLS,bool)
    common = eligible & (focal[:,0]>0) & (exterior[:,0]>0)
    count = int(focal[eligible,0].sum())
    n = int(focal[common,0].sum())
    info = dict(**meta,sites=count,matched=n,unmatched=count-n,
                strata=int(common.sum()),background_sites=int(exterior[common,0].sum()))
    check(np.all(focal[:,0]>=0) and np.all(exterior[:,0]>=0),"Nonnegative counts")
    raw = focal[eligible,1:].sum(0)*1e6/count if count else np.full(6,np.nan)
    obs = exp = np.full(6,np.nan)
    if n:
        obs = focal[common,1:].sum(0)*1e6/n
        weights = focal[common,0]/exterior[common,0]
        exp = (weights @ exterior[common,1:])*1e6/n
    for i,kind in enumerate(CATEGORIES):
        r = dict(**info,kind=kind,raw_between=fmt(raw[i]),between=fmt(obs[i]),expected_between=fmt(exp[i]))
        if both:
            for prefix,u in (("raw_",raw),("",obs),("expected_",exp)):
                r[prefix+"woman"] = fmt(u[i+2])
                r[prefix+"infant"] = fmt(u[i+4])
                r[prefix+"excess"] = fmt(u[i]-(u[i+2]+u[i+4])/2)
            r["delta"] = fmt((obs[i]-(obs[i+2]+obs[i+4])/2)-(exp[i]-(exp[i+2]+exp[i+4])/2))
        else:
            r["delta_between"] = fmt(obs[i]-exp[i])
        yield r


def controls(begin,end,limits):
    width = end-begin
    for j in range(int(np.ceil((limits[0]-begin)/width)), int(np.floor((limits[1]-end)/width))+1):
        lo,hi = begin+j*width,end+j*width
        if hi<=38.5 or lo>=70:
            yield lo,hi
