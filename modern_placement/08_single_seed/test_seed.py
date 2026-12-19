"""Small tests with fabricated records and the sealed public decision history."""
import json
import sqlite3
import unittest
from contextlib import closing
import zlib

from routes import Network, intersect
from seed import requests, query


class SinglePersonTest(unittest.TestCase):
    def test_reversed_and_missing(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.executescript("CREATE TABLE members (person, seed); CREATE TABLE intervals (seed, payload);")
            row = {"a": "A0003", "b": "B0011", "seed": "X"}
            db.execute("INSERT INTO intervals VALUES (?,?)", ("X", zlib.compress(json.dumps([row, [], []]).encode())))
            db.executemany("INSERT INTO members VALUES (?,?)", [(k, "X") for k in ("B0011", "A0003")])
            self.assertEqual(list(query(db, "B0011")), list(query(db, "A0003")))
            self.assertEqual(list(query(db, "A0010")), [])
            for name in ("B0467", "A1449", "B001", "unregistered"):
                with self.assertRaises(ValueError):
                    list(query(db, name))

    def test_interval_must_survive_every_step(self):
        start = [("4", 2, 14)]
        first = intersect(start, [("4", 1, 8), ("5", 2, 14)])
        self.assertEqual(first, [("4", 2, 8)])
        self.assertEqual(intersect(first, [("4", 4, 16)]), [("4", 4, 8)])
        self.assertFalse(intersect(first, [("4", 5, 16)]))
        self.assertFalse(intersect([], [("4", 2, 14)]))

    def test_routes_do_not_imply_continuity(self):
        obj = Network.__new__(Network)
        obj.assay = {k: k for k in "abc"}
        obj.names = obj.assay.copy()
        obj.plans = {("a", "expand"): [
            dict(origin=a, target=b, depth=i, cycle=i, slot=1, score=3, partner="none", check="pass")
            for i, (a,b) in enumerate(("ab", "bc"), 1)]}
        obj.edges = {("a", "b"): [("1", 1., 12.)], ("b", "c"): [("1", 3., 22.)]}
        start = dict(seed="S", chrom="1", start_cm=2, end_cm=14)
        def last():
            return list(obj.follow(start, "a", {"c"}, "expand"))[-1]
        self.assertEqual(last()["same_interval_candidate"], 1)
        self.assertEqual(last()["common_cm"], 9.)
        obj.edges["a","b"] = [("2", 1., 12.)]
        self.assertEqual(last()["replicated_path"], 1)
        self.assertEqual(last()["same_interval_candidate"], 0)
        obj.edges["a","b"] = []
        self.assertEqual(last()["replicated_path"], 0)

    def test_queue_preserves_both_partners(self):
        people = {n: dict(mean_ce=i, full_date=str(i), assay="test") for i, n in enumerate(("past","recent"))}
        rows = [dict(seed=s, partner=k, window="w", chrom=8, start_cm=7, end_cm=19,
                     start_bp=1, end_bp=50) for s,k in [("x","A0100"),("y","B0011")]]
        paths = [dict(seed=s, recent="recent", earlier="past") for s in ("x","y")]
        merged, = requests(rows, paths, people)
        self.assertEqual((merged["partners"], merged["status"]), ("A0100,B0011","pending"))
        with self.assertRaises(ValueError):
            requests(rows, [dict(paths[0], recent="past", earlier="recent")], people)


if __name__ == "__main__":
    unittest.main()
