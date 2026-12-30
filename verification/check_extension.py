"""Check the least favorable comparison using actual categorical probabilities."""
import numpy as np


def kl(p, q):
    return np.sum(p * np.log(p / q))


def intended(theta, r):
    return (1 + .62 * np.cos(theta + 2 * np.pi * np.arange(r) / r)) / r


def check():
    rng = np.random.default_rng(42)
    for r in (2, 3, 5):
        W = .65 * np.eye(r) + .15 / r + .20 * rng.dirichlet(np.ones(r), r).T
        for step in (.01, .005, .001):
            p, z = intended(.87, r), intended(.87 + step, r)
            v = W @ p - W @ z
            shifted = W + v[:, None]
            eta = .1 / r
            assert shifted.min() > eta
            assert np.linalg.svd(shifted, compute_uv=False)[-1] > .25
            assert np.allclose(shifted.sum(axis=0), 1)
            assert np.linalg.norm(shifted @ z - W @ p) < 1e-14
            wrong = W.copy()
            wrong[:, 0] += v
            assert np.linalg.norm(wrong @ z - W @ p) > 1e-6
            for C, R in ((50, 50000), (50000, 50), (100, 100)):
                worst = C * max(kl(u, w) for u, w in zip(W.T, shifted.T))
                signal = R * kl(W @ p, W @ z)
                assert 0 < min(worst, signal) <= min(C, R) * (v @ v) / eta
    print("Passed shift, single-column control and both KL comparisons.")


if __name__ == "__main__":
    check()
