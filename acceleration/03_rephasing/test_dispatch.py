"""Synthetic callbacks only. Do not start external programs or open devices."""
from threading import Barrier
import unittest

from dispatch import Dispatcher, Job, execute


def jobs(n):
    return [Job(i, float(n-i)) for i in reversed(range(n))]


class Admissions(unittest.TestCase):
    def test_reduce_and_restore(self):
        q = Dispatcher(jobs(8), workers=3, clients=2)
        self.assertEqual(q.admit(), [(0, "direct"), (1, "direct"), (2, "packed")])
        q.set_limit(0)
        q.finish(2)
        self.assertEqual(q.admit(), [(3, "packed")])
        q.finish(1, failed=True)
        q.set_limit(1)
        self.assertEqual(q.admit(), [(4, "packed")])
        self.assertEqual(q.running[0], "direct")
        q.finish(0)
        self.assertEqual(q.admit(), [(5, "direct")])
        self.assertEqual(q.failed, {1})
        self.assertEqual(q.completed, {0, 2})
        with self.assertRaises(ValueError):
            q.finish(0)

    def test_eligibility_and_tie(self):
        q = Dispatcher([Job(1, 3, False), Job(3, 2), Job(2, 2)], workers=2)
        self.assertEqual(q.admit(), [(2, "direct"), (1, "packed")])
        self.assertEqual(q.admit(), [])
        q.finish(1)
        self.assertEqual(q.admit(), [(3, "packed")])

    def test_invalid(self):
        for bad in ([Job(0, 1), Job(0, 2)], [Job(0, float("nan"))], [Job(0, 0)]):
            with self.assertRaises(ValueError):
                Dispatcher(bad)
        for kw in (dict(workers=0), dict(clients=-1), dict(clients=.5)):
            with self.assertRaises(ValueError):
                Dispatcher([], **kw)
        self.assertEqual(execute([], None), {})

    def test_execute(self):
        # A fixed, ordered tuple represents the complete target list for every job.
        targets = ("first", "second", "third", "fourth")
        rendezvous = Barrier(2, timeout=5)

        def invoke(i, mode):
            if i in (0, 1):
                rendezvous.wait()
            return mode, targets

        got = execute(jobs(12), invoke, workers=2, clients=1, client_limit=lambda: 12)
        self.assertEqual(set(got), set(range(12)))
        self.assertEqual((got[0][0], got[1][0]), ("direct", "packed"))
        self.assertTrue(all(order is targets for mode, order in got.values()))

    def test_dynamic(self):
        limits = iter([0, 1, 0])
        self.assertEqual(execute(jobs(3), lambda i, m: m, client_limit=lambda: next(limits)),
                         {0: "packed", 1: "direct", 2: "packed"})

    def test_stop_admission_on_error(self):
        seen = []

        def invoke(i, mode):
            seen.append(i)
            if i == 1:
                raise RuntimeError("failed callback")

        with self.assertRaisesRegex(RuntimeError, "failed callback"):
            execute(jobs(4), invoke)
        self.assertEqual(seen, [0, 1])


if __name__ == "__main__":
    unittest.main()
