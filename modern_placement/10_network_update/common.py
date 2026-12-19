"""Evidence common to the public measurement and the compact verifier."""
import csv
import hashlib
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE/"outputs"
WORK = HERE/"work"
SOURCE = "409bf994e8a8f4214bdac2b45a583171c13b4db7"
MATRIX = "a3393fc8ef4401357229a8bc6534551c49044d03a14821f63b10a257acaa0a8b"
FIELDS = ("in_n", "in_tv", "in_diff", "in_diff_tv", "out_n", "out_tv", "out_diff", "out_diff_tv")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows, fields=None):
    rows = list(rows)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def vote(row):
    n,t,d,v,m,u,e,w = [Decimal(row[k]) for k in FIELDS]
    require(all(x == int(x) for x in (n,t,m,u)) and 0 <= v <= t <= n and
            0 <= d-v <= n-t and 0 <= w <= u <= m and 0 <= e-w <= m-u, "marker counts")
    if n < 30 or t < 6 or m < 300 or u < 60 or not e or not w:
        return "sparse"
    return "pass" if 10*d*m < 9*e*n and v*u < w*t else "fail"


def masked(c, x, y):
    return (c == 6 and x <= 35000000 and y >= 25000000) or (c == 8 and x <= 13000000 and y >= 7000000)


def key(a,b):
    return tuple(sorted((a,b)))
