"""Rational checks for the nonlinear lower bound and a finite grid experiment.
No numerical logs are trusted in the certificate. The experiment below tests
only the finite configuration law, not the blocklength limit in the proof.
"""

import random
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

from small_exact import FD5, ensure, profile, respects

# H,K,X,Y,P.  Integer rows encode binary vectors, low coordinate first.
BINARY = [
    [[1, 2], [4], [5], [6], [4]],
    [[1, 2], [4, 8], [5], [10], [1, 2]],
    [[1, 2], [4, 8], [5], [5, 10], [2, 4]],
    [[1, 2], [4, 8], [5, 10], [5], [2, 4]],
]
COSTS = [[2, 2, 2, 2, 1, 3], [2, 3, 3, 2, 4, 4], [2, 3, 4, 2, 3, 4], [2, 4, 3, 2, 3, 4]]
TARGET = [2, 4, 4, 3, 4]


def log_bracket(f, den=4096):
    """Bound log2(f) in an interval of length 1/den by integer exponentiation."""
    f = F(f)
    ensure(f >= 1)
    x, y = pow(f.numerator, den), pow(f.denominator, den)
    z = x.bit_length() - y.bit_length()
    if x < (y << z):
        z -= 1
    ensure(y << z <= x < y << (z + 1))
    return F(z, den), F(z + 1, den) if x != y << z else F(z, den)


def intervals(n, den=4096):
    ensure(n >= 4 and n % 2 == 0)
    m = n * n // 2
    t = 2 * n - 4
    av = log_bracket(n * n, den)
    L = [z + m for z in av]
    eps = [F(0), F(0)]
    for d in range(1, t + 2):
        p = F(comb(t, d - 1), 2**t)
        ell = log_bracket(F(comb(m - 1, d), 1) / p, den)
        info = log_bracket(F(m, m - d), den)
        for i in [0, 1]:
            L[i] += p * ell[i]
            eps[i] += p * info[i]
    return av, L, eps


def mixture(a, L, e):
    # exact weights, including the grid block last
    B = L - a + e
    return [
        (L - a - 2 * e - 1) / (5 * B),
        (4 * L - 9 * a + 2 * e + 6) / (10 * B),
        (L - a + 3 * e - 1) / (5 * B),
        (L - a + 3 * e - 1) / (5 * B),
        1 / B,
    ]


def verify_grid():
    for block, v in zip(BINARY, COSTS):
        r = profile(block)
        ensure(respects(r, FD5) and r[3] == r[28] == r[31])
        ensure([r[s] for s in [1, 6, 10, 12, 18, 28]] == v)
        ensure(3 * v[0] + v[1] + v[2] + 2 * v[3] + v[4] == 5 * v[5])
    # Purely linear matching lower bound, fixed capacities.
    linear = [F(1, 5), F(2, 5), F(1, 5), F(1, 5), F(1)]
    common = profile([[], [1], [1], [1], []])
    ensure(
        respects(common, FD5)
        and all(common[s] == 1 for s in (6, 10, 12, 18, 28))
        and common[1] == 0
    )
    ensure(
        [sum(c * w for c, w in zip(col, linear)) for col in zip(*(COSTS + [[0, 1, 1, 1, 1, 1]]))]
        == TARGET + [F(24, 5)]
    )
    a0, L0, e0 = intervals(10)
    # Clearing the common denominator 10(L-a+e), the identities below
    # are affine in a,L,e. Checking both endpoints in each coordinate is exact.
    bounds = []
    extra = [[[1], [2, 4], [3], [3, 4], [2]], [[1], [2], [], [3], [1]], [[1], [2], [3], [3], [2]]]
    extra_costs = [[1, 3, 3, 2, 2, 3], [1, 1, 2, 1, 2, 2], [1, 2, 2, 1, 1, 2]]
    for x, m in zip(extra, extra_costs):
        z = profile(x)
        ensure(respects(z, FD5) and z[31] == z[3] == z[28])
        ensure([z[j] for j in (1, 6, 10, 12, 18, 28)] == m)

    def uniform(s, t, C, Q):
        # (a,bX,bY,c,d,full) plus root costs. Each guard has full as a bound.
        charges = [s + t, t, t, s, t, 0]
        for v, w in zip(C, Q):
            charges = [x + w * y for x, y in zip(charges, v)]
        ensure(charges == [5] * 6)
        return s + t + charges[-1]

    ensure(uniform(F(15, 7), F(5, 7), [extra_costs[0], COSTS[1]], [F(5, 7)] * 2) == F(55, 7))
    uniform_bounds = []
    for a, L, e in product(a0, L0, e0):
        w = mixture(a, L, e)
        ensure(min(w) > 0)
        V = COSTS + [[a, L + a / 2, L + a / 2, L + e, L + a - 1, L + a]]
        T = [sum(c * t for c, t in zip(col, w)) for col in zip(*V)]
        gain = (1 - 2 * e) / (5 * (L - a + e))
        ensure(T == TARGET + [F(24, 5) + gain])
        ensure(gain > F(1, 1000))
        bounds.append(T[-1])
        den = 7 * L - 7 * a + 6 * e - 2
        u = 5 * (2 * L - 3 * a + 2 * e) / (2 * den)
        v = 5 * (a - 2) / (2 * den)
        s = 5 * (3 * L - 3 * a + 2 * e - 1) / den
        t = 5 * (L - a + e) / den
        ensure(min(s, t, u, v, den) > 0)
        q = uniform(s, t, extra_costs[1:] + [COSTS[3], V[-1]], [u, v, u, 5 / den])
        ensure(q == F(55, 7) + 5 * (1 - 3 * e) / (7 * den))
        ensure(q > F(55, 7) + F(1, 7000))
        uniform_bounds.append(q / 5)
    return dict(
        a=list(map(str, a0)),
        L=list(map(str, L0)),
        eps=list(map(str, e0)),
        linear="24/5",
        grid_lower=str(min(bounds)),
        strictly_above="4801/1000",
        uniform_linear="11/7",
        uniform_grid_lower=str(min(uniform_bounds)),
    )


def matching(n):
    return [
        ((i, j + s), (i + 1, j + 1 - s))
        for i in range(0, n, 2)
        for j in range(0, n, 2)
        for s in range(2)
    ]


def configuration(n, rng):
    pairs = matching(n)
    rng.shuffle(pairs)
    m = len(pairs)
    cells = []
    r = rng.getrandbits(m)
    rows = [r] * n
    cols = [r] * n
    for b, pair in enumerate(pairs):
        u, v = pair[:: rng.choice([1, -1])]
        cells.append((u, v))
        rows[v[0]] ^= 1 << b
        cols[v[1]] ^= 1 << b
    return cells, r, rows, cols


def trial(n=10, reps=512, seed=20261219):
    rng = random.Random(seed)
    m = n * n // 2
    hist = Counter()
    for _ in range(reps):
        cells, r, rows, cols = configuration(n, rng)
        seen = set()
        multiplicity = Counter()
        for b, pair in enumerate(cells):
            for l, (i, j) in enumerate(pair):
                seen.add((i, j))
                x, y = rows[i], cols[j]
                key = l ^ ((x >> b) & 1)
                ensure(key == (l ^ ((y >> b) & 1)) == ((r >> b) & 1))
                multiplicity[b, key] += 1
                hist[(x ^ y).bit_count()] += 1
        ensure(len(seen) == n * n and len(multiplicity) == m and set(multiplicity.values()) == {2})
    # Check positions and crossing counts for every designated h-cell.
    pairs = matching(n)
    for ix, pair in enumerate(pairs):
        for i, j in pair:
            hits = Counter(
                sum(x == i or y == j for x, y in other) for z, other in enumerate(pairs) if z != ix
            )
            ensure(hits[2] == 1 and hits[1] == 2 * n - 4)
    return dict(
        n=n,
        seed=seed,
        configurations=reps,
        cells_tested=reps * n * n,
        observed_histogram=dict(sorted(hist.items())),
        theoretical="1+Binomial(2n-4,1/2)",
    )


if __name__ == "__main__":
    import json

    print(json.dumps({"integer_certificate": verify_grid(), "finite_check": trial()}, indent=1))
