"""Two rounds on unchanged loci. Discovery paths never see reserved genotypes."""
from dataclasses import dataclass
import numpy as np

from study import require


@dataclass
class Panel:
    dip: np.ndarray        # modern typed followed by medieval imputed
    raw: np.ndarray        # medieval observed followed by later observed
    freq: np.ndarray
    tv: np.ndarray

    def subset(self, choose):
        return Panel(self.dip[:,choose], self.raw[:,choose], self.freq[choose], self.tv[choose])


def interval(data, s, dense=False):
    keys = data['keys']
    offset = s.chrom*10**9
    lo,hi = np.searchsorted(keys, [offset+s.left, offset+s.right+1])
    if dense:
        ix = np.arange(lo,hi)
        f = data['freq'][ix]
        ix = ix[data['mask'][ix] & (f>=.05) & (f<=.95)]
        split = ((keys[ix]-offset)//250000)%2==0
        p = Panel(data['imp'][:,ix], data['raw'][31:,ix], data['freq'][ix], data['tv'][ix])
    else:
        a,b = np.searchsorted(data['common'], [lo,hi])
        keep = np.arange(a,b)
        f = data['f'][keep]
        keep = keep[(f>=.05) & (f<=.95) & data['mask'][data['common'][keep]]]
        ix = data['common'][keep]
        split = data['disc'][keep]
        dip = np.vstack([data['modern'][:,keep], data['imp'][:,ix]])
        p = Panel(dip, data['raw'][:,ix], data['f'][keep], data['tv'][ix])
    return p.subset(split), p.subset(~split)


@dataclass
class Template:
    allele: np.ndarray   # 0 or 2 when resolved, 1 for heterozygous in all, 3 otherwise
    joint: int
    bad: int

    def __post_init__(self):
        self.use = (self.allele==0)|(self.allele==2)
        self.n = int(self.use.sum())
        self.ok = self.n>=32 and self.bad<=.025*self.joint

    def resolve(self, extra):
        x = self.allele.copy()
        mask = (x==1)&((extra==0)|(extra==2))
        x[mask] = extra[mask]
        return Template(x, self.joint, self.bad)


def template(p, seed):
    g = p.dip[list(seed)]
    called = (g<3).all(0)
    zero, two = (g==0).any(0), (g==2).any(0)
    conflict = zero & two & called
    x = np.where(~called | conflict, 3, np.where(zero,0,np.where(two,2,1)))
    return Template(x, int(called.sum()), int(conflict.sum()))


@dataclass
class Metric:
    n: np.ndarray
    value: np.ndarray
    expected: np.ndarray
    tv_n: np.ndarray
    tv_value: np.ndarray
    tv_expected: np.ndarray
    enough: np.ndarray
    screen: np.ndarray
    replicate: np.ndarray

    def detail(self, i, prefix):
        return {prefix+k:round(float(getattr(self,k)[i]),6) for k in
                ('n','value','expected','tv_n','tv_value','tv_expected')}


def evidence(p, t, raw=False, rng=None):
    """Diploid conflict counts or standardized observed-allele excess."""
    x = t.allele[t.use]
    v = p.tv[t.use]
    f = np.where(x==2,p.freq[t.use],1.-p.freq[t.use]).astype(float)
    g = (p.raw if raw else p.dip)[:,t.use]
    called = g<3
    n = called.sum(1)
    tv_n = called[:,v].sum(1)
    if raw:
        same = np.where(g==1,.5,(g==x).astype(float))
        if rng is not None:
            same[rng.random(g.shape)<.5] = 1.
        def measure(mask, total):
            baseline = mask @ f
            var = mask @ (f*(1-f))
            z = (total-baseline)/np.sqrt(np.maximum(1e-12,var))
            return z, baseline
        value, expected = measure(called,(same*called).sum(1))
        tv_value, tv_expected = measure(called & v,(same*called*v).sum(1))
        enough = n>=25
        screen = enough & (value>=2.5)
        replicate = screen & (tv_n>=5) & (tv_value>0)
    else:
        bad = ((g==0)&(x==2)) | ((g==2)&(x==0))
        value, tv_value = bad.sum(1), bad[:,v].sum(1)
        expected = called @ ((1-f)**2)
        tv_expected = (called & v) @ ((1-f)**2)
        enough = (n>=32) & (expected>=4.)
        screen = enough & (value<=np.maximum(1,.025*n))
        replicate = screen & (tv_n>=6) & (tv_value<tv_expected)
    return Metric(n, value, expected, tv_n, tv_value, tv_expected,
                  enough & t.ok, screen & t.ok, replicate & t.ok)


class Test:
    def __init__(self, p, t, held):
        self.t = t
        self.d = evidence(p,t)
        self.r = evidence(p,t,True)
        self.pass_mask = np.r_[self.d.replicate, self.r.replicate[31:]] if held else np.r_[
            self.d.screen, self.r.screen[31:]]
        self.enough = np.r_[self.d.enough,self.r.enough[31:]]
        if held:
            self.enough &= np.r_[self.d.tv_n>=6,self.r.tv_n[31:]>=5]
            m = self.r
            # Only imputed medieval recipients need the additional raw check.
            raw_ok = (m.n>=10)&(m.tv_n>=3)
            self.enough[325:356] &= raw_ok[:31]
            self.pass_mask[325:356] &= (raw_ok & (m.value>0) & (m.tv_value>0))[:31]

    def detail(self, i, prefix):
        metrics = self.d if i<356 else self.r
        out = metrics.detail(i if i<356 else i-325,prefix)
        for name in ('n','value','tv_n','tv_value'):
            out[prefix+'direct_'+name] = (round(float(getattr(self.r,name)[i-325]),6)
                                          if 325<=i<356 else 'NA')
        return out


def expand(p, original, first):
    """Choose one parent per new target using discovery markers exclusively."""
    proposed = {}
    parents = np.flatnonzero(first[:len(p.dip)])
    candidates = []
    for i in parents:
        t = original.resolve(p.dip[i])
        if t.n>original.n:
            candidates.append((original.n-t.n, int(i), t))
    for _,i,t in sorted(candidates):
        test = Test(p,t,False)
        for j in np.flatnonzero(test.pass_mask & ~first):
            proposed.setdefault(int(j), (i,test))
    return proposed


def mask(x):
    return np.packbits(x,bitorder='little').tobytes().hex()


def trace(data, s, ids, prior):
    indices = [ids.index(k) for k in s.members]
    member = np.isin(np.arange(len(ids)),indices)
    known = np.isin(ids,list(prior))
    search, check = interval(data,s)
    orig = template(search,indices)
    d = Test(search,orig,False)
    first = d.pass_mask & ~member
    paths = {j:v for j,v in expand(search,orig,first).items() if not member[j]}
    # The path choice and screening finish before accessing check genotypes.
    base = template(check,indices)
    h = Test(check,base,True)
    validated = first & h.pass_mask
    checks = {}
    details = []
    for j in sorted(set(np.flatnonzero(first)) | set(paths)
                    | ({ids.index(s.recovery)} if s.recovery else set())):
        parent, ds = paths.get(j,(None,d))
        if parent is not None and parent not in checks:
            checks[parent] = Test(check,base.resolve(check.dip[parent]),True)
        hs = checks.get(parent,h)
        parent_ok = parent is None or validated[parent]
        accepted = ds.pass_mask[j] and hs.pass_mask[j] and h.pass_mask[j] and parent_ok
        details.append(dict(seed=s.seed, target=ids[j], prior=int(known[j]),
                            recovery=int(ids[j]==s.recovery), round=1 if parent is None else 2,
                            parent=ids[parent] if parent is not None else 'NA',
                            parent_ok=int(parent_ok), added_search=ds.t.n-orig.n,
                            added_check=hs.t.n-base.n, discovery=int(ds.pass_mask[j]),
                            check=int(hs.pass_mask[j]), original_check=int(h.pass_mask[j]),
                            accepted=int(accepted), **ds.detail(j,'d_'), **hs.detail(j,'h_'),
                            **d.detail(j,'base_d_'),
                            **h.detail(j,'base_h_')))
    audit = dict(seed=s.seed, search_sites=len(search.freq),check_sites=len(check.freq),
                 search_joint=orig.joint,search_bad=orig.bad,search_forced=orig.n,
                 check_joint=base.joint,check_bad=base.bad,check_forced=base.n,
                 template_ok=int(orig.ok and base.ok), first=first.sum(),
                 parents=len(checks), second=len(paths), accepted_first=validated.sum(),
                 accepted_second=sum(r['accepted'] for r in details if r['round']==2))
    ledger = dict(seed=s.seed, eligible=mask(~(member|known)), original=mask(~member),
                  possible=mask(d.enough & h.enough), discovery=mask(first),
                  check=mask(h.pass_mask), validated=mask(validated))
    return audit, ledger, details


def dense(data, s, ids, rng):
    members = [ids.index(k)-325 for k in s.members]
    d,h = interval(data,s,True)
    td,th = template(d,members), template(h,members)
    ds,hs = evidence(d,td,True),evidence(h,th,True)
    sd,sh = evidence(d,td,True,rng),evidence(h,th,True,rng)
    enough = ds.enough & hs.enough & (hs.tv_n>=5)
    require(len(enough)==328, 'Historical coverage')
    rows = [dict(seed=s.seed,target=ids[356+i],d_forced=td.n,h_forced=th.n,
                 **ds.detail(i,'d_'),**hs.detail(i,'h_')) for i in np.flatnonzero(ds.screen)]
    flags = dict(seed=s.seed, d_forced=td.n,h_forced=th.n,d_bad=td.bad,h_bad=th.bad,
                 template_ok=int(td.ok and th.ok), possible=mask(enough),
                 discovery=mask(ds.screen), check=mask(hs.replicate),
                 simulated=mask(sd.screen & sh.replicate))
    return flags,rows
