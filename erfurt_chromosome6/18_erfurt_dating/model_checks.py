"""An independent analytical check on the core-conditioned simulator, before window selection."""
from math import exp, expm1, sqrt
import sys
from calibrate import DATES, SETTINGS, check_structure, simulator, verify, WORK, check, save


def analytical(n, year, extra):
    # Probability that every branch survives extra Morgans. The total branch
    # length is 2T - a + sum(t_i), with n-2 independent tilted times t_i.
    _, gen, sample = SETTINGS["core_only"]
    T = (2000-year)/gen
    a = 0 if n==4 else (2000-sample)/gen

    def integral(rate):
        return -expm1(-rate*T)/rate

    return exp(-extra*(2*T-a)) * (integral(.08+extra)/integral(.08))**(n-2)


def checks(src, ends):
    run = simulator(src, ends)
    for n, years in DATES.items():
        for year in years:
            seed, N = 440000+n*2000+year, 4096
            rows, tries = run(n,"core_only",year,N,N,seed)
            check(len(rows)==tries==N,"unselected test")
            check_structure(rows,n)
            # The shortest pairwise extension equals the shortest edge
            # extension because every edge belongs to at least one path.
            p = n*(n-1)//2
            both = rows[:,1:1+2*p].reshape(N,2,p).min(axis=2)
            for sides in (1,2):
                observed = int((both[:,:sides]>1.).all(axis=1).sum())
                expected = analytical(n,year,.01*sides)
                z = (observed-N*expected)/sqrt(N*expected*(1-expected))
                check(abs(z)<5,("extension law", n, year, sides, z))
                yield dict(tips=n,year=year,seed=seed,draws=N,sides=sides,observed=observed,
                           probability=round(expected,9),standard_errors=round(z,6))


if __name__=="__main__":
    verify()
    src, ends, dest = [WORK/k for k in sys.argv[1:]]
    dest.mkdir()
    save(dest/"model_checks.tsv",checks(src,ends))
