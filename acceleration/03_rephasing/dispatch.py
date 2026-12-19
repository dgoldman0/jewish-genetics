"""Admission control for independent, whole regional invocations. The caller owns all I/O."""
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class Job:
    region: int
    predicted_s: float
    eligible: bool = True


def _limit(value, minimum):
    if type(value) is not int or value < minimum:
        raise ValueError(f"expected an integer >= {minimum}")
    return value


class Dispatcher:
    """The event loop owns this object. A device job occupies a worker too."""

    def __init__(self, jobs, workers=1, clients=1):
        self.workers = _limit(workers, 1)
        self.set_limit(clients)
        self.pending = sorted(jobs, key=lambda x: (-x.predicted_s, x.region))
        ids = {job.region for job in self.pending}
        if len(ids) != len(self.pending):
            raise ValueError("duplicate region")
        if any(not isfinite(j.predicted_s) or j.predicted_s <= 0 for j in self.pending):
            raise ValueError("expected finite positive cost estimates")
        self.running = {}
        self.completed = set()
        self.failed = set()

    def set_limit(self, clients):
        """A lower ceiling takes effect on future admissions. Active jobs finish."""
        self.clients = _limit(clients, 0)

    @property
    def busy(self):
        return sum(mode == "direct" for mode in self.running.values())

    def admit(self):
        """Fill idle workers. Use the highest-cost eligible job for each available device."""
        starts = []
        while self.pending and len(self.running) < self.workers:
            idx = None
            if self.busy < self.clients:
                idx = next((i for i, j in enumerate(self.pending) if j.eligible), None)
            job = self.pending.pop(0 if idx is None else idx)
            mode = "packed" if idx is None else "direct"
            self.running[job.region] = mode
            starts.append((job.region, mode))
        return starts

    def finish(self, region, *, failed=False):
        if region not in self.running:
            raise ValueError("unknown or already completed region")
        del self.running[region]
        (self.failed if failed else self.completed).add(region)


def execute(jobs, invoke, *, workers=1, clients=1, client_limit=None):
    """Call invoke(region, mode) once per region, preserving the supplied job definition.

    The caller binds the ordered target list, reference, seed, thread count and
    destination in invoke. client_limit(), if supplied, is polled at admission
    boundaries, up to the clients ceiling. On error, drain running calls and propagate the first exception.
    """
    q = Dispatcher(jobs, workers, clients)
    results, outstanding = {}, {}
    failure = None
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while q.pending or outstanding:
            if failure is None:
                if client_limit is not None:
                    q.set_limit(min(clients, _limit(client_limit(), 0)))
                for region, mode in q.admit():
                    outstanding[pool.submit(invoke, region, mode)] = region
            if not outstanding:
                break
            finished, _ = wait(outstanding, return_when=FIRST_COMPLETED)
            for future in finished:
                region = outstanding.pop(future)
                error = future.exception()
                q.finish(region, failed=error is not None)
                if error is None:
                    results[region] = future.result()
                elif failure is None:
                    failure = error
    if failure is not None:
        raise failure
    return results
