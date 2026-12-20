"""Run the 3 cM network search from pinned public data."""
from pathlib import Path
import argparse

from materials import files, OUT
from groups import historical, modern


def main(args):
    paths = files(args)
    people = historical(paths)
    people_modern = modern(paths)
    print(len(people),"historical records and",sum(len(z[-1]) for z in people_modern.values()),"modern people")
    if args.audit:
        return
    from analysis import run
    run(paths,people,people_modern,args.out)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("cache","woman","infant","counts","prepared","imputed"):
        p.add_argument(name,type=Path)
    p.add_argument("--audit",action="store_true")
    p.add_argument("--out",type=Path,default=OUT)
    main(p.parse_args())
