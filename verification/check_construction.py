#!/usr/bin/env python3
"""Finite checks for the fixed-alphabet phase-metrology construction (stdlib only)."""

from collections import Counter, defaultdict
from fractions import Fraction
import cmath
import math
import random

I_LEFT = math.pi / 6
I_RIGHT = math.pi / 3
PHI = 0.0
M0 = 0.5
C0 = max(1 / M0, math.pi / 2)
ALPHA = min(1.0, math.pi / (2 * C0))
TOL = 2e-10


def add(*operators):
    out = defaultdict(Fraction)
    for op in operators:
        for word, coeff in op.items():
            out[word] += coeff
    return {word: coeff for word, coeff in out.items() if coeff}


def scale(op, c):
    return {word: c * coeff for word, coeff in op.items() if c * coeff}


def tensor_one(op, letter):
    return {word + letter: coeff for word, coeff in op.items()}


def observables(d):
    """Exact Pauli expansion of the recursive Hermitian operators."""
    ops = [{"X": Fraction(1)}]
    B = 1
    for j in range(2, d + 1):
        radius = B + 1
        radop = add({"I" * (j - 1): Fraction(radius)}, ops[0])
        ops = [tensor_one(radop, "X"), tensor_one(radop, "Y")] + [
            tensor_one(op, "I") for op in ops[1:]
        ]
        B = radius + B
    return ops, B


def l1(op):
    return sum(abs(c) for c in op.values())


def effects(d):
    K = d + 1
    ops, B = observables(d)
    lam = Fraction(1, 2 * K * d * B)
    base = {"I" * d: Fraction(1, K)}
    E = [add(base, scale(op, lam)) for op in ops]
    E += [add(base, scale(add(*ops), -lam))]
    return E, ops, B, lam


def curve_stages(theta, b, d, phi=PHI):
    f = (math.cos(theta - phi),)
    B = 1
    yield f
    for j in range(2, d + 1):
        radius = B + 1 + f[0]
        angle = b ** (j - 1) * theta
        f = (radius * math.cos(angle), radius * math.sin(angle), *f[1:])
        B = 2 * B + 1
        yield f


def curve(theta, b, d, phi=PHI):
    return list(curve_stages(theta, b, d, phi))[-1]


def curve_and_derivative(theta, b, d):
    F = (math.cos(theta - PHI),)
    D = (-math.sin(theta - PHI),)
    B = 1
    for j in range(2, d + 1):
        nu = b ** (j - 1)
        radius = B + 1 + F[0]
        cosine, sine = math.cos(nu * theta), math.sin(nu * theta)
        F = (radius * cosine, radius * sine, *F[1:])
        D = (D[0] * cosine - radius * nu * sine,
             D[0] * sine + radius * nu * cosine, *D[1:])
        B = 2 * B + 1
    return F, D


def likelihood(theta, b, d, phi=PHI):
    lam = 1 / (2 * (d + 1) * d * (2 ** d - 1))
    f = curve(theta, b, d, phi)
    return tuple(1 / (d + 1) + lam * x for x in f) + (
        1 / (d + 1) - lam * sum(f),
    )


def dist(x, y):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(x, y)))


def pauli_action(word, i):
    """Little-endian wire ordering; output index and complex multiplier."""
    j, coeff = i, 1j ** 0
    for k, letter in enumerate(word):
        bit = (i >> k) & 1
        if letter == "X":
            j ^= 1 << k
        elif letter == "Y":
            j ^= 1 << k
            coeff *= -1j if bit else 1j
        elif letter == "Z":
            coeff *= -1 if bit else 1
        elif letter != "I":
            raise ValueError(letter)
    return j, coeff


def expect(op, amplitudes):
    total = 0j
    for word, coeff in op.items():
        for i, amp in amplitudes.items():
            j, multiplier = pauli_action(word, i)
            total += float(coeff) * amplitudes.get(j, 0j).conjugate() * multiplier * amp
    assert abs(total.imag) <= TOL, total
    return total.real


def logical_state(theta, nus, phi=PHI):
    d = len(nus)
    return {
        x: cmath.exp(1j * sum((nu * theta - (phi if j == 0 else 0.0)) * ((x >> j) & 1)
                             for j, nu in enumerate(nus))) / math.sqrt(2 ** d)
        for x in range(1 << d)
    }


def encode_index(x, nus):
    physical = 0
    shift = 0
    for j, nu in enumerate(nus):
        if (x >> j) & 1:
            physical |= ((1 << nu) - 1) << shift
        shift += nu
    return physical


def ghz_state(theta, nus, phi=PHI):
    """Construct the sparse physical amplitudes from individual phase calls."""
    d = len(nus)
    amplitudes = {}
    for x in range(1 << d):
        y = encode_index(x, nus)
        # One phase contribution per excited physical sensor, plus known offset.
        amplitudes[y] = cmath.exp(1j * (y.bit_count() * theta - phi * (x & 1))) / math.sqrt(2 ** d)
    return amplitudes


def lift_word(word, nus):
    out = []
    for letter, nu in zip(word, nus):
        if letter == "I":
            out.append("I" * nu)
        elif letter == "X":
            out.append("X" * nu)
        elif letter == "Y":
            out.append("Y" + "X" * (nu - 1))
        elif letter == "Z":
            out.append("Z" + "I" * (nu - 1))
        else:
            raise ValueError(letter)
    return "".join(out)


def lift(op, nus):
    return {lift_word(word, nus): coeff for word, coeff in op.items()}


def check_effects():
    cases = 0
    for d in range(2, 8):
        K = d + 1
        E, ops, B, lam = effects(d)
        ident = "I" * d
        assert B == 2 ** d - 1 and len(E) == K
        assert add(*E) == {ident: Fraction(1)}
        # Exact lower bound on each minimum eigenvalue from Pauli coefficient norms.
        for effect in E:
            lower = effect.get(ident, 0) - sum(abs(c) for s, c in effect.items() if s != ident)
            assert lower >= Fraction(1, 2 * K), (d, lower)
        for op in ops:
            assert all(isinstance(c, Fraction) for c in op.values())
            assert l1(op) <= B
        # Independently reconstruct the effects of the random term measurement.
        mix = [{ident: Fraction(1, K) - lam * l1(op)} for op in ops] + [
            {ident: Fraction(1, K) - lam * sum(l1(op) for op in ops)}
        ]
        assert all(op[ident] >= 0 for op in mix)
        total_option_probability = sum(op[ident] for op in mix)
        for j, op in enumerate(ops):
            for word, coeff in op.items():
                option_probability = 2 * lam * abs(coeff)
                total_option_probability += option_probability
                # option_probability (I +/- sign(coeff) P)/2
                mix[j] = add(mix[j], {ident: lam * abs(coeff)}, {word: lam * coeff})
                mix[-1] = add(mix[-1], {ident: lam * abs(coeff)}, {word: -lam * coeff})
        assert total_option_probability == 1 and E == mix
        cases += 1
    print(f"PASS rational POVM normalization, Pauli-norm positivity, and sealed random realization ({cases} K values)")


def check_likelihoods():
    cases = 0
    for d, b in [(2, 2), (2, 5), (3, 2), (3, 3), (4, 2)]:
        nus = [b ** j for j in range(d)]
        E, ops, B, _ = effects(d)
        all_words = {word for op in E for word in op}
        for word in all_words:
            # Test the full action (including the Y sign) on all logical basis states.
            for x in range(1 << d):
                z, factor = pauli_action(word, x)
                physical, physical_factor = pauli_action(lift_word(word, nus), encode_index(x, nus))
                assert physical == encode_index(z, nus) and factor == physical_factor
        for phi in (0.0, 0.17):
            for theta in (I_LEFT, 0.67, I_RIGHT):
                f = curve(theta, b, d, phi)
                q = likelihood(theta, b, d, phi)
                logical = logical_state(theta, nus, phi)
                physical = ghz_state(theta, nus, phi)
                assert abs(sum(abs(v) ** 2 for v in physical.values()) - 1) < TOL
                assert dist(tuple(expect(op, logical) for op in ops), f) < TOL
                assert dist(tuple(expect(effect, logical) for effect in E), q) < TOL
                assert dist(tuple(expect(lift(effect, nus), physical) for effect in E), q) < TOL
                assert min(q) >= 1 / (2 * (d + 1)) - TOL
                assert abs(sum(q) - 1) < TOL
                cases += 1
    print(f"PASS recursive likelihood against explicit logical and physical GHZ amplitudes ({cases} cases)")


def choose_base(n, d):
    """Integer root, avoiding floating-point rounding in the query ledger."""
    b = 1
    while d * (b + 1) ** (d - 1) <= n:
        b += 1
    return b


def check_budget():
    cases = 0
    for d in range(2, 8):
        for n in (d * 2 ** (d - 1), d * 3 ** (d - 1) - 1, d * 3 ** (d - 1),
                  d * 7 ** (d - 1) + 1):
            b = choose_base(n, d)
            nus = [b ** j for j in range(d)]
            assert b >= 2 and sum(nus) <= n
            assert nus[-1] >= n / (d * 2 ** (d - 1))
            assert sum(nus) - d == sum(nu - 1 for nu in nus)
            cases += 1
    print(f"PASS integer frequencies, charged oracle limits and GHZ preparation ledger ({cases} cases)")


def check_geometry():
    pairs = 0
    near = 0
    for d in (2, 3, 4):
        for b in (2, 3, 6):
            nu = b ** (d - 1)
            theta = [I_LEFT + (I_RIGHT - I_LEFT) * i / 320 for i in range(321)]
            values = [curve(t, b, d) for t in theta]
            for t, f in zip(theta, values):
                stages = list(curve_stages(t, b, d))
                for j in range(2, d + 1):
                    z = stages[j - 1]
                    recovered = (math.hypot(z[0], z[1]) - (2 ** (j - 1)), *z[2:])
                    assert dist(recovered, stages[j - 2]) < TOL
                ff, D = curve_and_derivative(t, b, d)
                assert dist(ff, f) < TOL
                assert math.sqrt(sum(x * x for x in D)) >= nu - TOL
                # Finite-difference derivative check, independent of the recursion formula.
                h = 1e-6 / nu
                fd = tuple((p - m) / (2 * h) for p, m in zip(curve(t + h, b, d), curve(t - h, b, d)))
                assert dist(fd, D) <= 2e-6 * (1 + math.sqrt(sum(x*x for x in D)))
            for i, (t, f) in enumerate(zip(theta, values)):
                for j in range(i + 1, len(theta)):
                    delta = dist(f, values[j])
                    pairs += 1
                    if delta <= ALPHA / b:
                        near += 1
                        assert theta[j] - t <= C0 * delta / nu + TOL, (d, b, t, theta[j], delta)
    assert near > 0
    print(f"PASS finite global inverse, successive radius recovery, derivative ({pairs} phase pairs; {near} within inverse radius)")


def decoder_grid(b, d, R):
    L = math.sqrt(1 + sum(b ** (2 * (j - 1)) * (2 ** j - 1) ** 2 for j in range(2, d + 1)))
    m = math.ceil((I_RIGHT - I_LEFT) * L * math.sqrt(R))
    grid = [I_LEFT + (I_RIGHT - I_LEFT) * i / m for i in range(m + 1)]
    return grid, [curve(t, b, d) for t in grid]


def decode_counts(counts, R, b, d, grid, curves):
    assert sum(counts) == R
    lam = 1 / (2 * (d + 1) * d * (2 ** d - 1))
    empirical = tuple((counts[i] / R - 1 / (d + 1)) / lam for i in range(d))
    idx = min(range(len(curves)), key=lambda j: dist(curves[j], empirical))
    return grid[idx], empirical, curves[idx]


def check_decoder():
    rng = random.Random(318021)
    near = 0
    trials = 0
    # More than one fine-frequency winding across the band at b=16.
    d, b = 2, 16
    phase_points = (I_LEFT, 0.63, 0.82, I_RIGHT)
    for R in (20_000, 1_000_000):
        grid, curves = decoder_grid(b, d, R)
        errors = []
        for theta in phase_points:
            q = likelihood(theta, b, d)
            f = curve(theta, b, d)
            for _ in range(3):
                hist = Counter(rng.choices(range(d + 1), weights=q, k=R))
                counts = [hist[i] for i in range(d + 1)]
                estimate, empirical, fitted = decode_counts(counts, R, b, d, grid, curves)
                error = dist(empirical, f)
                fitted_delta = dist(fitted, f)
                # Grid and fitted-curve bound hold for every sample, not just favorable outcomes.
                assert fitted_delta <= 2 * error + 1 / math.sqrt(R) + TOL
                if fitted_delta <= ALPHA / b:
                    near += 1
                    assert abs(estimate - theta) <= C0 * fitted_delta / b ** (d - 1) + TOL
                assert I_LEFT <= estimate <= I_RIGHT
                errors.append((estimate - theta) ** 2)
                trials += 1
        print(f"  observed grid-decoder MSE at K={d+1}, b={b}, R={R}: {sum(errors)/len(errors):.6g}")
    # Also test the grid decoder in dimensions greater than two with rounded exact probabilities.
    for d, b in ((3, 3), (4, 2)):
        R = 100_000
        grid, curves = decoder_grid(b, d, R)
        for theta in phase_points:
            q = likelihood(theta, b, d)
            raw = [R * p for p in q]
            counts = [math.floor(x) for x in raw]
            for j in sorted(range(len(q)), key=lambda j: raw[j] - counts[j], reverse=True)[:R-sum(counts)]:
                counts[j] += 1
            estimate, empirical, fitted = decode_counts(counts, R, b, d, grid, curves)
            f = curve(theta, b, d)
            fitted_delta = dist(fitted, f)
            assert fitted_delta <= 2 * dist(empirical, f) + 1 / math.sqrt(R) + TOL
            assert fitted_delta <= ALPHA / b
            assert abs(estimate - theta) <= C0 * fitted_delta / b ** (d - 1) + TOL
            trials += 1
            near += 1
    assert near > 0
    print(f"PASS all-shot empirical-grid decoding and finite fitting inequalities ({trials} trials; {near} within inverse radius)")


def main():
    check_effects()
    check_likelihoods()
    check_budget()
    check_geometry()
    check_decoder()
    print("PASS construction checks; finite examples are not proofs of the asymptotic threshold.")


if __name__ == "__main__":
    main()
