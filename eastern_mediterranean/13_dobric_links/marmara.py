"""Run chromosome 18 analyses on one consistent set of people and alleles."""
from evidence import inputs
from panel import build
from selection import prior, retest
from sharing import comparison
from outward import screen


def run(paths,dest):
    h,groups,people = build(paths,dest)
    print("Recovered both prior studies",flush=True)
    prior(h,groups,dest)
    retest(h,groups["extra"],dest)
    print("Selection controls complete",flush=True)
    comparison(h,dest)
    print("Copy comparisons complete",flush=True)
    screen(h,groups,people,dest)


if __name__=="__main__":
    run(*inputs(medieval=False))
