"""Exact small-cone arguments. Only the Python 3.10+ standard library is needed.

A linear component over F_q is specified by one list of row vectors for each
attribute. Integers in these lists encode vectors by little-endian q-ary digits.
All ranks and every coefficient in this module are checked exactly.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def ensure(ok, *msg):
    if not ok:
        raise ValueError(msg)


def primitive(v):
    d = gcd(*v)
    ensure(d > 0)
    return tuple(x // d for x in v)


def dd_cone(ineq):
    """Rows mean >=0. The matrices below have full column rank.
    Start with a simplicial cone. Add the remaining constraints one at a time.
    An edge of the slice crosses the new hyperplane iff adjacent old rays
    have opposite signs. Their common tight rows define their least face.
    It has exactly those two old rays iff the two rays are adjacent.
    """
    n = len(ineq[0])
    basis = {}
    other = []
    for row in ineq:
        xs = list(map(F, row)) + [F(0)] * n
        for u, p in sorted(basis.items()):
            f = xs[u]
            if f:
                xs = [a - f * b for a, b in zip(xs, p)]
        piv = next((i for i, x in enumerate(xs[:n]) if x), None)
        if piv is None:
            other.append(row)
        else:
            xs[n + len(basis)] = 1
            z = xs[piv]
            xs = [x / z for x in xs]
            for u, p in basis.items():
                if p[piv]:
                    basis[u] = [a - p[piv] * b for a, b in zip(p, xs)]
            basis[piv] = xs
    ensure(len(basis) == n, "rank")
    rays = {}
    for j in range(n):
        v = [basis[i][n + j] for i in range(n)]
        d = lcm(*(x.denominator for x in v))
        rays[primitive([int(d * x) for x in v])] = ((1 << n) - 1) ^ (1 << j)
    for k, row in enumerate(other):
        zbit = 1 << (n + k)
        pos = []
        neg = []
        new = {}
        co = [(i, x) for i, x in enumerate(row) if x]
        inc = [0] * (n + k)
        for j, (r, active) in enumerate(rays.items()):
            v = sum(r[i] * w for i, w in co)
            if v >= 0:
                new[r] = active | (zbit if v == 0 else 0)
            if v > 0:
                pos.append((r, active, v))
            if v < 0:
                neg.append((r, active, v))
            a = active
            while a:
                l = a & -a
                inc[l.bit_length() - 1] |= 1 << j
                a -= l
        for p, P, a in pos:
            for q, Q, b in neg:
                s = P & Q
                if s.bit_count() < n - 2:
                    continue
                z = s
                hits = (1 << len(rays)) - 1
                while z:
                    l = z & -z
                    hits &= inc[l.bit_length() - 1]
                    z -= l
                if hits.bit_count() == 2:
                    v = primitive([a * y - b * x for x, y in zip(p, q)])
                    new[v] = s | zbit
        rays = new
    for r in rays:
        ensure(all(sum(a * x for a, x in zip(r, row)) >= 0 for row in ineq), "ray", r)
    return sorted(rays)


def ingl(x, y, a, b):
    # Ingleton slack, in entropy coordinates
    return [x | y, x | a, x | b, y | a, y | b], [x, y, x | y | a, x | y | b, a | b]


def cone_rays(n, keys=(), ingleton=False):
    total = (1 << n) - 1
    cl = [total if any(u & k == k for k in keys) else u for u in range(total + 1)]
    ms = sorted(set(cl) - {0})
    eqs = set()

    def add(plus, minus):
        d = Counter(cl[x] for x in plus)
        d.subtract(cl[x] for x in minus)
        if any(d.get(y, 0) for y in ms):
            eqs.add(tuple(d.get(y, 0) for y in ms))

    singles = [1 << i for i in range(n)]
    for x in singles:
        add([total], [total ^ x])
    for x, y in combinations(singles, 2):
        for k in range(1 << n):
            if not (x | y) & k:
                add([k | x, k | y], [k, k | x | y])
    if ingleton:
        for p in permutations(singles, 4):
            add(*ingl(*p))
    rows = sorted(eqs, key=lambda a: (sum(bool(x) for x in a), a))
    rays = dd_cone(rows)
    return sorted(tuple([0] + [r[ms.index(t)] for t in cl[1:]]) for r in rays)


def profile(space, q=2):
    """Compute ranks by spanning finite vector spaces. q must be 2 or 3."""
    ensure(q in (2, 3))

    def plus(a, b):
        if q == 2:
            return a ^ b
        c = 0
        i = 1
        while a or b:
            c += i * ((a + b) % 3)
            a //= 3
            b //= 3
            i *= 3
        return c

    spans = [{0}]
    for vs in space:
        ensure(all(type(v) is int and v > 0 for v in vs))
        extra = []
        for init in spans:
            w = init
            for v in vs:
                v2 = plus(v, v)
                w = w | {plus(a, v) for a in w} | ({plus(a, v2) for a in w} if q == 3 else set())
            extra.append(w)
        spans += extra

    def rank(w):
        r = 0
        while q**r < len(w):
            r += 1
        ensure(q**r == len(w))
        return r

    return tuple(rank(w) for w in spans)


def forward(n, order=None):
    prefix = 0
    for i in range(n) if order is None else order:
        s = prefix
        while True:
            yield s, 1 << i
            if not s:
                break
            s = (s - 1) & prefix
        prefix |= 1 << i


def respects(h, fds):
    return all(h[u | v] == h[u] for u, v in fds)


def small_four():
    rays = set(cone_rays(4))
    linear = set(cone_rays(4, ingleton=True))
    # The ten F3 types, permuted. The last plane has normal (1,1,1).
    types = [[[]] * (4 - i) + [[1]] * i for i in range(1, 5)] + [
        [[], [1], [3], [4]],
        [[1], [1], [3], [4]],
        [[1], [3], [4], [7]],
        [[1], [3], [4], [1, 3]],
        [[1], [3], [9], [13]],
        [[1], [3], [9], [7, 19]],
    ]
    actual = {profile(z, 3) for z in types for z in permutations(z)}
    ensure(len(rays) == 41 and len(linear) == 35 and linear == actual)
    bad = set()
    for a, b in combinations([1, 2, 4, 8], 2):
        r = tuple(
            0 if i == 0 else (4 if i == a + b else min(4, i.bit_count() + 1)) for i in range(16)
        )
        bad.add(r)
        x, y = [t for t in [1, 2, 4, 8] if t not in (a, b)]
        g = profile([{a: [1, 2], b: [4, 8], x: [1, 4], y: [2 ^ 8]}[t] for t in [1, 2, 4, 8]])
        ensure(all(gi <= ri for gi, ri in zip(g, r)))
        ensure(all(gi == 4 for gi, ri in zip(g, r) if ri == 4))
        ensure(all(g[i] == g[i | j] for i in range(16) for j in range(16) if r[i] == r[i | j]))
    ensure(rays == linear | bad and len(bad) == 6)
    return {"Shannon_rays": len(rays), "Ingleton_rays": len(linear), "substituted": len(bad)}


# H,K,X,Y,P. Both HK and XYP are keys on the reduced face.
W = (0, 2, 3, 5, 2, 4, 4, 5, 2, 4, 4, 5, 3, 5, 5, 5, 2, 3, 4, 5, 4, 4, 5, 5, 4, 4, 5, 5, 5, 5, 5, 5)
FD5 = ((3, 4), (3, 8), (5, 16), (9, 16), (14, 16))


def four_cuts(h=W):
    # Grouped Ingleton inequalities can include repetitions, intersections and
    # empty arguments. A common conditioning set can be inserted into all four
    # arguments since the sum of the ten coefficients is zero.
    lo = None
    pairs = list(combinations(range(32), 2)) + [(j, j) for j in range(32)]
    for a, b in pairs:
        ab = h[a | b]
        for x, y in pairs:
            xy = x | y
            z = (
                h[xy]
                + h[x | a]
                + h[y | a]
                + h[x | b]
                + h[y | b]
                - h[x]
                - h[y]
                - h[xy | a]
                - h[xy | b]
                - ab
            )
            if lo is None or z < lo:
                lo = z
    ensure(lo >= 0, "Ingleton", lo)
    return {
        "ordered_quadruples": 32**4,
        "after_pair_symmetries": len(pairs) ** 2,
        "minimum_slack": lo,
    }
