"""A single NPU stream computes all chromosome counts for the frozen calibration."""
import os
from pathlib import Path
import sys
from time import perf_counter as clock
import hashlib

import numpy as np

from shared_run import WORK, require, threads, write
from integer import M, K, N, Neural, cpu, check
from reserved import Mapped, native


class Chromosomes(Mapped):
    def __init__(self, op, g, refs):
        self.op, self.g, self.refs = op, g, refs
        self.pack = native()
        self.left = self.allocate(M)
        self.right = self.allocate(N)
        self.output = op.tensor((M, N), dtype=np.int32)

    def fill_group(self, tensors, j, sites, people):
        mask, code = tensors[j]
        rows, cols = mask.shape
        require(len(people) <= rows and len(sites) <= cols and sites.min() >= 0 and
                sites.max() < self.g.shape[1] and people.min() >= 0 and people.max() < len(self.g),
                "valid input addresses")
        self.pack(self.g, people, sites, self.g.shape[1], len(people), len(sites), rows, cols,
                  mask.numpy_view(), code.numpy_view())
        mask.to("npu")
        code.to("npu")

    def subset(self, positions, blocks):
        result = np.zeros((2, len(self.g), len(self.refs)), dtype="i4")
        chunks = 0
        for start in range(0, len(positions), K[0]):
            sites = positions[start:start+K[0]].astype("i4")
            j = int(len(sites) <= K[1])
            self.fill_group(self.right, j, sites, self.refs)
            for block in blocks:
                for row in range(0, len(block), M):
                    a = block[row:row+M]
                    self.fill_group(self.left, j, sites, a)
                    for k in range(2):
                        self.op.ops[K[j]](self.left[j][k], self.right[j][k], self.output)
                        result[k, a, :] += self.output.numpy()[:len(a), :len(self.refs)]
            chunks += 1
        result[1] = result[0]-result[1]
        return result, chunks


def run(fd, target, audit):
    threads()
    with np.load(WORK/"grid.npz") as f:
        flags, refs, slices, shape = (f[k] for k in ("tv", "refs", "slices", "shape"))
    require(tuple(shape) == (5939, 442422) and len(refs) == 500 and flags.sum() == 73900, "grid")
    with os.fdopen(fd, "rb") as stream:
        g = np.memmap(stream, dtype="u1", mode="r", shape=tuple(shape))
    require(g.max() <= 3, "genotype code")
    blocks = np.array_split(np.arange(len(g)), 12)
    device = Chromosomes(Neural(), g, refs)
    total = np.zeros((2, 2, len(g), len(refs)), dtype="i4")
    report = []
    for chrom, left, right in slices:
        t = clock()
        tv = flags[left:right]
        both, n = device.subset(left+np.flatnonzero(~tv), blocks)
        trans, m = device.subset(left+np.flatnonzero(tv), blocks)
        both += trans
        total[0] += both
        total[1] += trans
        elapsed = clock()-t
        fingerprint = hashlib.sha256(both.tobytes()+trans.tobytes()).hexdigest()
        failures = checked = 0
        if audit:
            for a in blocks:
                want = cpu(g[:, left:right], tv, a, refs)
                got = tuple((x[0, a], x[1, a]) for x in (both, trans))
                for row in check(want, got):
                    checked += row["pairs"]
                    failures += sum(v for k, v in row.items() if k.endswith("_errors"))
            require(failures == 0, (chrom, failures))
        report.append(dict(chrom=int(chrom), sites=len(tv), tv=int(tv.sum()), tiles=n+m,
                           checked=checked, errors=failures, seconds=round(elapsed, 6), sha256=fingerprint))
        print("chromosome", chrom, "count time", round(elapsed, 3), "s", flush=True)
    write("verify_counts" if audit else "timed_counts", report, WORK)
    if not audit:
        np.save(target, total, allow_pickle=False)


if __name__ == "__main__":
    run(int(sys.argv[1]), Path(sys.argv[2]), sys.argv[3] == "audit")
