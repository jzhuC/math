"""Conditional copies for the five-variable instance. The two shared variables
are the low bits X,Y; each of t identically distributed triples is H,K,P.
Symmetrization exchanges X and Y, and permutes the triples. The proof checker
uses a separate implementation and checks the expanded primal on all subsets.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

import numpy as np
from scipy.optimize import linprog

from cones import combine, dump, matrix, plus, rat, recover, solve, subs


def sym(t):
    rows = []
    total = (1 << (3 * t + 2)) - 1
    slots = {}

    @lru_cache(None)
    def var(e):
        base = (e & 3).bit_count()
        xs = [(e >> (2 + 3 * i)) & 7 for i in range(t)]
        if 3 in xs or 7 in xs:
            base = 2
        if base:
            xs = [x | 4 if x & 1 else x for x in xs]
        if base == 2:
            xs = [x | 4 if x & 2 else x for x in xs]
        if not (base or any(xs)):
            return 0
        key = (base, *sorted(z for z in xs if z))
        return slots.setdefault(key, len(slots) + 1)

    def add(tag, lst, b=0):
        d = combine(*[(var(e), c) for e, c in lst])
        if d:
            rows.append((tag, d, b))

    for u, b in [(4, 2), (9, 4), (3, 3), (24, 4)]:
        add(("cap", u), [(u, 1)], b)
    out = var(19)
    for i in [1, 4, 8, 16]:
        add(("mono", i), [(total ^ i, 1), (total, -1)])
    add(("copy",), [(31, t), (3, 1 - t), (total, -1)])
    pairs = [(1, 2)] + [(1, z) for z in (4, 8, 16)] + list(combinations([4, 8, 16], 2))
    pairs += [(x, y << 3) for x in (4, 8, 16) for y in (4, 8, 16) if y >= x]
    for x, y in pairs:
        p = (max(x, y).bit_length()) // 3
        if p > t:
            continue
        for a in subs(((1 << (3 * p + 2)) - 1) ^ x ^ y):
            if x != 1 and a & 3 == 2:
                continue
            if x >= 4 and y >= 32 and x << 3 == y and ((a >> 2) & 7) > ((a >> 5) & 7):
                continue
            for tail in combinations_with_replacement(range(8), t - p):
                k = a + sum(v << (2 + 3 * (i + p)) for i, v in enumerate(tail))
                add(("cmi", x, y, k), [(k, 1), (k | x | y, 1), (k | x, -1), (k | y, -1)])
    unique = {}
    for tag, row, b in rows:
        unique[(tuple(sorted(row.items())), b)] = (tag, row, b)
    for i in range(total + 1):
        var(i)
    return list(unique.values()), slots, out, var


def packed(x):
    return tuple(sum(1 << i for i, t in enumerate(x) if t == v) for v in (1, 2, 3))


def symbolic(v, t):
    b = (v & 3).bit_count()
    z = [(v >> (2 + 3 * j)) & 7 for j in range(t)]
    if any((x & 3) == 3 for x in z):
        b = 2
    if b:
        z = [x | 4 if (x & 1 or (b == 2 and x & 2)) else x for x in z]
    z = sorted(x for x in z if x)
    if b < 2:
        return {(b, *z): 1} if z or b else {}
    r = Counter({(2,): 1 - len(z)})
    for x in z:
        r[(2, x)] += 1
    return r


def grouped(t):
    """Enumerate grouped conditional mutual informations and conditional
    entropies modulo symmetry. Find a sparse certificate in this dictionary.
    """
    ix = [symbolic(v, t) for v in range(1 << (3 * t + 2))]
    keys = sorted({k for col in ix for k in col.keys()})
    slots = {k: i + 1 for i, k in enumerate(keys)}
    base = [{slots[k]: v for k, v in c.items() if v} for c in ix]
    unique = {}
    pairs = list(map(packed, combinations_with_replacement(range(4), 2)))
    triples = list(map(packed, product(range(4), repeat=3)))
    for u in combinations_with_replacement(triples, t):
        x, y, z = [sum(v << (3 * i + 2) for i, v in enumerate(col)) for col in zip(*u)]
        for i, j, l in pairs:
            a, b, k = x | i, y | j, z | l
            if not b:
                continue
            if not a:
                row = plus((1, base[k]), (-1, base[k | b]))
                tag = ("nonneg", b, k)
            else:
                row = plus((1, base[k]), (1, base[k | a | b]), (-1, base[k | a]), (-1, base[k | b]))
                tag = ("cmi", a, b, k)
            if not row:
                continue
            sign = tuple(sorted(row.items()))
            cost = sum(e.bit_count() for e in tag[1:])
            if sign not in unique or unique[sign][0] > cost:
                unique[sign] = (cost, tag, row)
    return [(tag, aa, 0) for _, tag, aa in unique.values()], slots


def certify(t, path=None):
    R, s, o, var = sym(t)
    sol = solve(len(s), R, {o: 1})
    value, h, d = recover(len(s), R, {o: 1}, sol)
    primal = ["0"] + [str(h[var(j) - 1]) for j in range(1, 1 << (3 * t + 2))]
    # For these two proofs recover the canonical target to avoid numerical
    # solver degeneracy in the four original cost weights.
    z = {2: [19, 11, 4, 4, 9, 3], 3: [28, 18, 5, 5, 15, 4]}[t]
    if F(sum(a * b for a, b in zip(z[1:], [2, 4, 4, 3, 4])), z[0]) != value:
        raise ArithmeticError(value)
    r, slots = grouped(t)
    target = {
        slots[(2, 4)]: z[0],
        slots[(0, 1)]: -z[1],
        slots[(1, 2)]: -z[2] - z[3],
        slots[(2,)]: -z[4],
        slots[(0, 6)]: -z[5],
    }
    a, b = matrix(len(slots), r)
    obj = np.array([target.get(i, 0) for i in range(1, len(slots) + 1)])
    costs = np.array([1 + sum(i.bit_count() for i in tag[1:]) * 0.007 for tag, _, _ in r])
    ans = linprog(costs, A_eq=a.T, b_eq=obj, method="highs-ds")
    if not ans.success:
        raise ArithmeticError(ans.message)
    show = [[list(tag), str(rat(w))] for (tag, _, _), w in zip(r, ans.x) if w > 1e-7]
    result = dict(
        t=t,
        vars="XY" + "HKPhkpuvq"[: 3 * t],
        value=str(value),
        weights=z,
        primal=primal,
        identity=show,
    )
    if path:
        dump(path, result)
    return result


if __name__ == "__main__":
    for t in (2, 3):
        c = certify(t, f"certificates/copies_{t}.json")
        print(t, c["value"], len(c["identity"]))
