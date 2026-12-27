"""LP rows for entropy bounds. Bits are in the order given by model['vars'].
A row (tag, a, b) encodes sum_s a[s] h(s) <= b. The empty column is removed.
Only this discovery module uses an LP solver. The proof checker is standalone.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def subs(mask):
    s = mask
    while True:
        yield s
        if not s:
            break
        s = (s - 1) & mask


def mask(names, word):
    return sum(1 << names.index(x) for x in set(word))


def word(names, s):
    return "".join(x for i, x in enumerate(names) if s & (1 << i))


def combine(*pairs):
    a = defaultdict(int)
    for s, v in pairs:
        a[s] += v
    return {s: v for s, v in a.items() if s and v}


def plus(*pairs):
    return combine(*((s, w * v) for w, a in pairs for s, v in a.items()))


def cmi(i, j, k=0):  # positive I(i;j|k)
    return combine((i | k, 1), (j | k, 1), (k, -1), (i | j | k, -1))


def zy(a, b, x, y, k=0):
    # left minus right in the <=0 orientation, also valid conditioned on k.
    return combine(
        (k | x, 2),
        (k | y, 2),
        (k | a, 1),
        (k | x | y, -3),
        (k | a | x, -3),
        (k | a | y, -3),
        (k | b | x, -1),
        (k | b | y, -1),
        (k | a | b, 1),
        (k | a | x | y, 4),
        (k | b | x | y, 1),
    )


@lru_cache(None)
def elemental(n):
    allm = (1 << n) - 1
    rows = []
    for x in bits(allm):
        rows.append((("mono", x), combine((allm ^ x, 1), (allm, -1)), 0))
    for x, y in combinations(bits(allm), 2):
        for k in subs(allm ^ x ^ y):
            rows.append((("cmi", x, y, k), {i: -v for i, v in cmi(x, y, k).items()}, 0))
    return rows


@lru_cache(None)
def singles_zy(n, conditioned=False):
    total = (1 << n) - 1
    return [
        (("ZY", a, b, x, y, k), zy(a, b, x, y, k), 0)
        for a, b, x, y in permutations(bits(total), 4)
        if x < y
        for k in (subs(total ^ a ^ b ^ x ^ y) if conditioned else [0])
    ]


def stats(model):
    names = model["vars"]
    rows = []
    for j, (e, b) in enumerate(model["caps"]):
        steps = mask(names, e)
        rows.append((("cap", j), {steps: 1} if steps else {}, F(b)))
    for j, (u, w) in enumerate(model["fds"]):
        l = mask(names, u)
        r = mask(names, w)
        rows.append((("fd", j), combine((l | r, 1), (l, -1)), 0))
    for j, (u, w, c, b) in enumerate(model.get("norm", [])):
        l = mask(names, u)
        r = mask(names, w)
        rows.append((("norm", j), combine((l | r, 1), (l, F(c) - 1)), F(b)))
    return rows


def matrix(ncols, rows):
    ai, aj, av, bb = [0], [], [], []
    for _, coeff, b in rows:
        for col, v in coeff.items():
            if v:
                aj.append(col - 1)
                av.append(float(v))
        ai.append(len(aj))
        bb.append(float(b))
    return csr_matrix((av, aj, ai), shape=(len(rows), ncols)), np.array(bb)


def solve(ncols, rows, obj, *, bounds=(None, None), opts=None):
    A, b = matrix(ncols, rows)
    c = np.zeros(ncols)
    for j, v in obj.items():
        c[j - 1] = -float(v)
    ans = linprog(
        c,
        A_ub=A,
        b_ub=b,
        bounds=bounds,
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
            **(opts or {}),
        },
    )
    if not ans.success:
        raise ArithmeticError(ans.message)
    return -ans.fun, ans.x, -ans.ineqlin.marginals


def solve_cq(model, extra=(), **kwargs):
    n = len(model["vars"])
    rows = stats(model) + elemental(n) + list(extra)
    out = mask(model["vars"], model["out"])
    return solve(2**n - 1, rows, {out: 1} if out else {}, **kwargs), rows


def rat(x, den=100000):
    return F(float(x)).limit_denominator(den)


def dot(a, x):
    return sum((v * x[i - 1] for i, v in a.items()), F(0))


def require(condition, *detail):
    if not condition:
        raise AssertionError(detail)


def check(ncols, rows, obj, x, d):
    require(len(x) == ncols and len(d) == len(rows))
    dual = defaultdict(F)
    bound = F(0)
    for (tag, a, b), w in zip(rows, d):
        require(w >= 0, tag, w)
        require(dot(a, x) <= b, tag, a, dot(a, x), b)
        if w:
            for i, v in a.items():
                dual[i] += w * v
            bound += w * b
    require({i: v for i, v in dual.items() if v} == obj, dual, obj)
    require(dot(obj, x) == bound)
    return bound


def recover(ncols, rows, obj, sol):
    approx, x, d = sol
    for den in [1000, 100000, 1000000, 10000000]:
        try:
            primal = [rat(t, den) for t in x]
            dual = [rat(t, den) for t in d]
            exact = check(ncols, rows, obj, primal, dual)
            return exact, primal, dual
        except AssertionError:
            if den == 10000000:
                raise


def dump(path, data):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n")


def make_cert(model, extra=(), path=None, **kwargs):
    sol, rows = solve_cq(model, extra, **kwargs)
    names = model["vars"]
    n = len(names)
    objective = mask(names, model["out"])
    v, x, d = recover(2**n - 1, rows, {objective: 1} if objective else {}, sol)
    nonbasic = [tag for tag, _, _ in extra]
    cert = {
        "model": model,
        "value": str(v),
        "extra": nonbasic,
        "primal": ["0"] + list(map(str, x)),
        "dual": [[list(row[0]), str(w)] for row, w in zip(rows, d) if w],
    }
    if path:
        dump(path, cert)
    return cert
