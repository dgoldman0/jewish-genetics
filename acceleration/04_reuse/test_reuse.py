"""Small offline cache tests. The public data are only needed for the study runs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from compact import Rows
from reuse import namespace, open_checked, pack, seal, study, unpack, window_hash
from shared_run import identity


class CacheTest(unittest.TestCase):
    def test_keys(self):
        token = namespace()
        with patch.object(study, "MANIFEST", "different"):
            self.assertNotEqual(token, namespace())
        with patch.object(study, "DEPTH", (100, 10)):
            self.assertNotEqual(token, namespace())
        with patch.object(np, "__version__", "different"):
            self.assertNotEqual(token, namespace())
        self.assertNotEqual(identity(["a", "b"]), identity(["b", "a"]))

    def test_round_trip(self):
        keys = [("x", "y", 100), ("x", "y", 25), ("y", "x", 25)]
        records = [(dict(origin=x, target=y, retained=p, score="NA"),
                    np.array([float(i), -np.inf]), np.array([.5, 1], dtype="f"))
                   for i, (x, y, p) in enumerate(keys)]
        with TemporaryDirectory() as folder:
            p = Path(folder)/"bundle.npz"
            seal(p, **pack(records))
            with open_checked(p) as f:
                seen = unpack(f)
            self.assertEqual(list(seen), keys)
            for i, k in enumerate(keys):
                self.assertEqual(window_hash(*seen[k][1:]), window_hash(*records[i][1:]))
            self.assertNotIn(("y", "x", 100), seen)
            p.write_bytes(p.read_bytes()[:-1])
            with self.assertRaisesRegex(ValueError, "damaged"):
                open_checked(p)

    def test_full_coordinates(self):
        g = Rows([7, 3], np.array([[0, 3], [1, 2]], dtype="u1"), 8)
        self.assertEqual(g[3].tolist(), [1, 2])
        self.assertEqual(g[7].tolist(), [0, 3])
        with self.assertRaises(KeyError):
            g[0]


if __name__ == "__main__":
    unittest.main()
