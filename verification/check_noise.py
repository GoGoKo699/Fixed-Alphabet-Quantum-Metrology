"""Finite checks for science/noisy_readout.md. Python 3.10+, standard library."""
from cmath import exp
from fractions import Fraction as F
from math import cos, e, floor, pi, sin, sqrt


def probe_moment(angle, visibility, count, power):
    """Sum the random walk by conditioning on how often X is used."""
    # A binomial X count, then independent binomial counts of positive signs.
    def binom(n, p):
        mass = (1 - p)**n
        yield mass
        for j in range(1, n + 1):
            mass *= (n - j + 1) * p / (j * (1 - p))
            yield mass

    px = (1 + visibility * cos(angle)) / 2
    py = (1 + visibility * sin(angle)) / 2
    out = 0j
    for nx, weight in enumerate(binom(count, 0.5)):
        ny = count - nx
        ys = [(1j * (2*j - ny), a) for j, a in enumerate(binom(ny, py))]
        for i, prob in enumerate(binom(nx, px)):
            x = 2*i - nx
            for y, b in ys:
                z = x + y
                direction = z / abs(z) if z else 1
                out += weight * prob * b * direction**power
    return out


def twirl(angle, power, count):
    v = e**(-0.5)
    grid = count + power + 1
    total = 0j
    for j in range(grid):
        beta = 2*pi*j/grid
        total += exp(-1j*power*beta) * probe_moment(angle+beta, v, count, power)
    return total / grid


def test_harmonics():
    # The first run uses the proved prescription. Smaller counts for higher
    # powers test the exact Fourier selection independently of concentration.
    for power, count in [(1, 64), (2, 11), (3, 12)]:
        c = twirl(0, power, count)
        assert c.real >= 1 - 8*e*power**2/count - 1e-11
        if count == 64*power**2:
            assert c.real > 0.5
        for theta in (0.39, 1.52):
            assert abs(twirl(theta, power, count) - c*exp(1j*power*theta)) < 1e-11
        print(f"q={power} B={count} coefficient={c.real:.9f}")


def test_budgets():
    total = 0
    for n in [1, 2, 7, 63, 256, 1000, 4097, 10**6, 10**9]:
        for sigma in [0, 0.001, 0.1, 0.51, 1/sqrt(n), 1]:
            u = min(n, sigma**-2) if sigma else n
            m = floor(u)
            top = floor(sqrt(n*u)/16)
            for k in {0, top, top//2, min(top, m-1), min(top, m+1)}:
                q, h = divmod(k, m)
                assert 64*q*q*m + h <= 9*n/16
                assert m*sigma*sigma <= 1+1e-12
                total += 1
            # Check the allocation for the full-output benchmark.
            a = 512
            cap = 8*a
            if n >= cap:
                j = 0
                while 2**(j+1) <= min(n/cap, u):
                    j += 1
                t = n//(cap*2**j)
                cost = sum(2*a*t*(j-i+1)*2**i for i in range(j+1))
                assert 0 < cost <= n
    print(f"{total} harmonic budgets checked, dyadic schedules fit")


def test_detector():
    # A rank-three square in the simplex with four extreme columns and zeros.
    def apply(p):
        a, b, c, d = p
        return ((a+b)/2, (a+d)/2, (b+c)/2, (c+d)/2)

    # On the first three columns this recovers each weight exactly.
    def recover(y):
        return (2*y[1], 2*(y[0]-y[1]), 2*y[3])

    def hellinger(p, q):
        return sum((sqrt(x)-sqrt(y))**2 for x, y in zip(p, q))

    weights = [(F(i, 6), F(j, 6), F(6-i-j, 6)) for i in range(7)
               for j in range(7-i)]
    for p in weights:
        y = apply((*p, 0))
        assert recover(y) == p
        for q in weights:
            assert hellinger(y, apply((*q, 0))) <= hellinger(p, q) + 1e-13
    for a in range(5):
        for b in range(5-a):
            for c in range(5-a-b):
                d = 4-a-b-c
                p = tuple(F(x, 4) for x in (a, b, c, d))
                delta = min(p[0], p[2])
                q = tuple(x + delta*s for x, s in zip(p, (-1, 1, -1, 1)))
                assert min(q) == 0 and sum(q) == 1 and apply(p) == apply(q)
    for r in range(3, 11):
        d = r-1
        bound = 4*sqrt(e)*d*(2**d-1)
        lam = 1/(16*r*d*(2**d-1))
        assert 1/r - lam*bound >= 1/(2*r)
    print("rank-three detector, support reduction and positivity checked")


if __name__ == "__main__":
    test_harmonics()
    test_budgets()
    test_detector()
