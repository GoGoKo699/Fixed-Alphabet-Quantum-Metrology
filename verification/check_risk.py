"""Finite checks of the dyadic traversal, charge carry and one-label inversion."""

import cmath
from math import comb, cos, exp, pi, sin, sqrt


def traversal(d, levels):
    """Return the path from corner 0 to corner e1 on a dyadic grid."""
    if not levels:
        return [(0,) * d]
    width = 1 << (levels - 1)
    subpath = traversal(d, levels - 1)

    def bits(word):
        return tuple(int(bit) for bit in f"{word:0{d}b}")

    gray = [i ^ (i >> 1) for i in range(1 << d)]
    crossings = [x ^ y for x, y in zip(gray, gray[1:])]
    result = []
    entry = 0
    for i, child in enumerate(gray):
        if i in (0, len(gray) - 1):
            axis = 1
        else:
            # Children in the text are numbered from one.
            axis = crossings[i] if i % 2 else crossings[i - 1]
        j = bits(axis).index(1)
        for pt in subpath:
            coords = list(pt)
            coords[0], coords[j] = coords[j], coords[0]
            vertex = tuple(
                h * width + (width - 1 - u if e else u)
                for u, h, e in zip(coords, bits(child), bits(entry))
            )
            result.append(vertex)
        if i < len(gray) - 1:
            entry ^= axis ^ crossings[i]
    return result


def check_grid(d, levels):
    path = traversal(d, levels)
    width = 1 << levels
    assert len(path) == len(set(path)) == width**d
    assert all(0 <= x < width for p in path for x in p)
    assert path[0] == (0,) * d
    assert path[-1] == (width - 1,) + (0,) * (d - 1)
    for j in range(1, levels):
        step = 1 << (j * d)
        for i in range(0, len(path), step):
            cells = {tuple(a >> j for a in p) for p in path[i : i + step]}
            assert len(cells) == 1
    seen = set()
    for p, q in zip(path, path[1:]):
        assert sum(abs(a - b) for a, b in zip(p, q)) == 1
        axis, = [i for i in range(d) if p[i] != q[i]]
        index = max(p[axis], q[axis])
        j = (index & -index).bit_length() - 1
        transverse = tuple(x >> j for i, x in enumerate(p) if i != axis)
        key = (axis, index, transverse)
        # Two parallel crossings of this gap must differ in transverse block.
        assert key not in seen
        seen.add(key)
    return len(path)


def symmetric_sector(b, visibility):
    """Project the full noisy product directly on normalized weight states."""
    dim = 1 << b
    rho = [[0.0] * (b + 1) for _ in range(b + 1)]
    for x in range(dim):
        for y in range(dim):
            i, j = x.bit_count(), y.bit_count()
            norm = dim * sqrt(comb(b, i) * comb(b, j))
            rho[i][j] += visibility ** ((x ^ y).bit_count()) / norm
    mass = sum(rho[i][i] for i in range(b + 1))
    assert 0 < mass <= 1
    return [[v / mass for v in row] for row in rho], mass


def check_phase(p, b, sigma):
    """Check the maximum spin sector, with a baseline for all other sectors."""
    n = p - 1 + p * b
    assert min(n, int(sigma**-2)) == p
    rho, mass = symmetric_sector(b, exp(-p * sigma**2 / 2))
    zeta = [
        sum(rho[i][i + k] for i in range(b + 1 - k))
        for k in range(b + 2)
    ]
    gamma = []
    for k in range(n + 1):
        ell, s = divmod(k, p)
        gamma.append(
            (1 - s / p) * exp(-sigma**2 * s / 2) * zeta[ell]
            + (s / p) * exp(-sigma**2 * (p - s) / 2) * zeta[ell + 1]
        )
    # Build the actual joint matrix, keeping one entry per ordered charge pair.
    entries = []
    for h in range(b + 1):
        for g in range(b + 1):
            for j in range(p):
                for l in range(p):
                    coeff = rho[h][g] * exp(-sigma**2 * abs(j - l) / 2) / p
                    entries.append((p * (h - g) + j - l, coeff))
    direct = [sum(w for k, w in entries if k == t) for t in range(n + 1)]
    mismatch = max(abs(x - y) for x, y in zip(gamma, direct))
    assert mismatch < 1e-12

    # A two-coordinate test curve, at frequencies exercising both charge digits.
    first, second = p + 1, 2 * p - 1
    grid = n + max(first, second) + 1
    scale = mass * min(gamma[first], gamma[second]) / 12
    label_error = 0.0
    for theta in (0.45, 1.37, 2.12):
        # Unused sectors emit a baseline label. No event is discarded.
        result = [(1 - mass) / 3] * 3
        for i in range(grid):
            y = 2 * pi * i / grid
            law = sum(
                w * cmath.exp(1j * k * (theta - y)) for k, w in entries
            ) / grid
            assert abs(law.imag) < 1e-12 and law.real >= -1e-12
            x1 = scale * cos(first * y) / (mass * gamma[first])
            x2 = scale * sin(second * y) / (mass * gamma[second])
            labels = (1 / 3 + x1, 1 / 3 + x2, 1 / 3 - x1 - x2)
            assert min(labels) >= 1 / 6 - 1e-12
            for j, value in enumerate(labels):
                result[j] += mass * law.real * value
        assert abs(sum(result) - 1) < 1e-12
        label_error = max(
            label_error,
            abs(result[0] - (1 / 3 + scale * cos(first * theta))),
            abs(result[1] - (1 / 3 + scale * sin(second * theta))),
        )
    assert label_error < 1e-12
    return mismatch, label_error


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    grids = [(2, 6), (3, 4), (4, 3), (5, 2), (6, 2)]
    vertices = sum(check_grid(d, levels) for d, levels in grids)
    print(f"{len(grids)} grids, {vertices} vertices checked")
    examples = [(2, 3, 0.7), (4, 6, 0.5), (7, 7, 0.37)]
    errors = [check_phase(*case) for case in examples]
    print(f"{len(examples)} spin examples, largest error {max(map(max, errors)):.3g}")
    print("Grid, harmonic response and label checks passed")


if __name__ == "__main__":
    main()
