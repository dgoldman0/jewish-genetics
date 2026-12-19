"""Small deterministic tests for the data boundary, cache and decision logic."""
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import discover
import engine
import ledger


class CacheTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"trial.db"
        self.key = ledger.key_for(("one", "two", 100), {"one": "aa", "two": "bb"})
        self.result = (dict(origin="one", target="two", retained=100, score="NA"),
                       np.array([.125, -np.inf], "d"), np.array([.5, 0], "f"))
        with ledger.transaction(self.path, "panel") as db:
            ledger.write_pair(db, self.key, self.result)

    def test_exact_windows_and_scores(self):
        with ledger.transaction(self.path, "panel") as db:
            row, local, flags = ledger.read_pair(db, self.key, 2)
            self.assertEqual(row["score"], "NA")
            self.assertEqual(local.tobytes(), self.result[1].tobytes())
            self.assertEqual(flags.tobytes(), self.result[2].tobytes())
            with self.assertRaises(ValueError):
                ledger.read_pair(db, self.key, 3)

    def test_endpoint_and_depth(self):
        with ledger.transaction(self.path, "panel") as db:
            for task, hashes in [(("one", "two", 10), ("aa", "bb")),
                                 (("two", "one", 100), ("aa", "bb")),
                                 (("one", "two", 100), ("aa", "changed"))]:
                key = ledger.key_for(task, dict(zip(("one", "two"), hashes)))
                self.assertIsNone(ledger.read_pair(db, key, 2))

    def test_wrong_panel(self):
        with self.assertRaises(ValueError), ledger.transaction(self.path, "other"):
            self.fail("Unexpected hit on a different panel")

    def test_corruption(self):
        with ledger.transaction(self.path, "panel") as db:
            db.db.execute("UPDATE items SET value=? WHERE kind='pair'", (b"altered",))
        with ledger.transaction(self.path, "panel") as db, self.assertRaises(ValueError):
            ledger.read_pair(db, self.key, 2)

    def test_interruption(self):
        with self.assertRaises(InterruptedError), ledger.transaction(self.path, "panel") as db:
            db.add("person", "new", b"data")
            raise InterruptedError
        with ledger.transaction(self.path, "panel") as db:
            self.assertEqual((db.count("person"), db.count("pair")), (0, 1))
            with self.assertRaises(sqlite3.IntegrityError):
                ledger.write_pair(db, self.key, self.result)


def public_catalogue():
    t, _ = engine.study.sources("screen")
    panel = engine.Panel.__new__(engine.Panel)
    panel.reg = engine.study.registry(t)
    panel.med, panel.old = engine.study.groups(panel.reg.people)
    panel.people = engine.catalogue(panel.reg, t["quality"])
    panel.ids = {k: int(v["idx"]) for k, v in panel.people.items()}
    return panel


class DiscoveryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = public_catalogue()

    def test_public_identifiers(self):
        p = self.panel
        p.validate(list(p.people))
        self.assertEqual(len(p.people), 952)
        for bad in [["unregistered"], ["I13861.AG"], ["ROQ4", "ROQ4"], ["I14738.SG"]]:
            with self.assertRaises(ValueError):
                p.validate(bad)

    def test_pending_is_distinct(self):
        check = discover.checker(self.panel, "archive")
        self.assertEqual(check("ROQ4", "I13862.AG"), "pass")
        self.assertEqual(check("ROQ4", "I14852.AG.TW"), "no_tract")
        self.assertEqual(check("ROQ4", "I14898.AG"), "pending")
        self.assertEqual(discover.checker(self.panel, "none")("ROQ4", "I13862.AG"), "pending")

    def test_history_from_measured_archive(self):
        p = self.panel
        rows = [r for r in engine.read(engine.ARCHIVE/"direct.tsv") if
                r["target"] in p.med and r["retained"] == "100"]
        model = discover.Search(p, rows, p.med)
        check = discover.checker(p, "archive")
        expected = engine.read(engine.ARCHIVE/"requests.tsv")
        for policy in ("expand", "fixed"):
            actual = [dict((k, str(v)) for k, v in item.items()) for root in p.med
                      for item in model.search(root, 100, policy, check)]
            self.assertEqual(actual, [r for r in expected if r["model"] == policy and r["retained"] == "100"])

    def test_no_branch_without_evidence(self):
        p = self.panel
        args = SimpleNamespace(roots=["ROQ4"], targets=["I13862.AG", "I14738.AG"],
                               policy="expand", checks="none")
        names, tasks, roots, targets = discover.candidates(p, args)
        self.assertEqual(len(tasks), 2)
        rows = [dict(origin=a, target=b, score=10, window=2, local=5) for a, b, _ in tasks]
        model = discover.Search(p, rows, targets)
        log = model.search(roots[0], 100, "expand", discover.checker(p, "none"))
        self.assertTrue(log and all(r["depth"] == 1 and r["check"] == "pending" for r in log))


if __name__ == "__main__":
    unittest.main()
