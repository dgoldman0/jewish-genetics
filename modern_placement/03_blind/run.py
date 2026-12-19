"""Replay the three pre-reveal steps in order."""
from pathlib import Path
import sys
from freeze import freeze
from arrays import align
from blind import blind


def main(cache):
    freeze(cache)
    align(cache)
    blind(cache)


if __name__=='__main__':
    main(Path(sys.argv[1]))
