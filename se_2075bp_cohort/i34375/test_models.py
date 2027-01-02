"""Check the three-person read model against known simulated inheritance patterns."""

import numpy as np

from copies import read_lk, scores, table
from diploid import thin


def test():
    rng = np.random.default_rng(734375)
    n = 2000
    p = rng.uniform(0.1, 0.9, n)
    genotypes = table(p, 3)
    for emission in genotypes.values():
        assert np.allclose(emission.sum((1, 2, 3)), 1)
    # Founders are independent. Shared labels represent one chromosome copy.
    for label, edges in zip(
        genotypes,
        [
            ("ab", "cd", "ef"),
            ("ab", "ac", "de"),
            ("ab", "cd", "ae"),
            ("ab", "cd", "ce"),
            ("ab", "ac", "bd"),
            ("ab", "ac", "cd"),
            ("ab", "cd", "ac"),
            ("ab", "ac", "bc"),
            ("ab", "ac", "ad"),
        ],
        strict=True,
    ):
        founders = {name: (rng.random(n) < p).astype(int) for name in "abcdef"}
        calls = np.array([founders[a] + founders[b] for a, b in edges]).T
        alt = rng.binomial(6, 0.01 + 0.49 * calls)
        counts = np.stack((6 - alt, alt), axis=2)
        labels, log = scores(p, read_lk(counts))
        assert labels[log.sum(0).argmax()] == label, label
        rev = scores(1 - p, read_lk(counts[:, :, ::-1]))[1]
        assert np.allclose(log, rev), label
    assert thin(np.array([1.0, 1.01, 1.07, 1.09, 1.16]), np.ones(5, bool)).tolist() == [0, 2, 4]
    print("Recovered the 9 simulated states and verified allele reversal and marker spacing.")


if __name__ == "__main__":
    test()
