"""Generate finite LP certificates. Requires SciPy. Independent audit in check.py."""

import argparse
import gzip
import json
import os
import warnings
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path

for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import csr_matrix


def fail_unless(condition, *context):
    if not condition:
        raise ArithmeticError(context)


@lru_cache(None)
def constraints(m):
    size = 1 << (2 + 3 * m)
    full = size - 1

    def canonical(a):
        triples = [(a >> (2 + 3 * i)) & 7 for i in range(m)]
        # Canonicalized by the number of common attributes and multiset
        # of triple masks. Apply all four implications on the way.
        s = (a & 3).bit_count()
        if any(x & 3 == 3 for x in triples):
            s = 2
        if s:
            triples = [x | 4 if (x & 1 or (s == 2 and x & 2)) else x for x in triples]
        return s, tuple(sorted(triples))

    keys = [canonical(a) for a in range(size)]
    classes = {k: i for i, k in enumerate(sorted(set(keys)))}
    index = [classes[k] for k in keys]
    fail_unless(index[0] == 0 and all(index[1:]))
    unique = {}

    def add(label, entries):
        row = {}
        for mask, c in entries:
            j = index[mask]
            if j:
                row[j] = row.get(j, 0) + c
        row = tuple(sorted((i, c) for i, c in row.items() if c))
        if row:
            unique.setdefault(row, label)

    for bit in (1 << j for j in range(2 + 3 * m)):
        add(("final", bit), [(full ^ bit, 1), (full, -1)])
    for x, y in combinations((1 << j for j in range(2 + 3 * m)), 2):
        a = full ^ x ^ y
        k = a
        while True:
            add(("cmi", x, y, k), [(k, 1), (k | x | y, 1), (k | x, -1), (k | y, -1)])
            if not k:
                break
            k = (k - 1) & a
    for sign in (-1, 1):
        add(
            ("copy", sign),
            [(full, -sign), (3, (1 - m) * sign)]
            + [(3 | (7 << (2 + 3 * i)), sign) for i in range(m)],
        )
    rows = [(label, row, F(0)) for row, label in unique.items()]
    return index, rows


def discover(m, delta):
    slots, pre = constraints(m)
    caps = [(4, 2), (9, 4), (10, 4), (3, 3), (24, 5 - delta), (15, 5), (21, 5), (22, 5), (27, 5)]
    rows = [(("cap", mask), [(slots[mask], 1)], F(rhs)) for mask, rhs in caps] + pre
    n = max(slots)
    values, cols, starts, rhs = [], [], [0], []
    for label, row, b in rows:
        for j, c in row:
            cols.append(j - 1)
            values.append(c)
        starts.append(len(cols))
        rhs.append(float(b))
    matrix = csr_matrix((values, cols, starts), shape=(len(rows), n))
    obj = [0] * n
    obj[slots[19] - 1] = -1
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options detected.*threads.*", category=OptimizeWarning
        )
        sol = linprog(
            obj,
            A_ub=matrix,
            b_ub=rhs,
            bounds=(None, None),
            method="highs-ds",
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
    fail_unless(sol.success, sol.message)
    f = lambda x: F(float(x)).limit_denominator(10**6)
    h = [F(0), *map(f, sol.x)]
    dual = []
    total = F(0)
    cost_slope = F(0)
    lhs = [F(0)] * (n + 1)
    for (label, row, b), w in zip(rows, map(f, -sol.ineqlin.marginals), strict=True):
        fail_unless(sum(c * h[j] for j, c in row) <= b, label, "primal")
        fail_unless(w >= 0, label, "dual")
        if not w:
            continue
        dual.append([list(label), str(w)])
        total += w * b
        if label == ("cap", 24):
            cost_slope -= w
        for j, c in row:
            lhs[j] += w * c
    fail_unless(lhs == [0, *[-a for a in obj]] and total == h[slots[19]], "dual identity")
    print(
        m,
        delta,
        total,
        "<=",
        total - cost_slope * delta,
        "+",
        cost_slope,
        "delta",
        len(dual),
        "terms",
    )
    return dict(
        m=m, delta=str(delta), value=str(total), primal=[str(h[s]) for s in slots], dual=dual
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "rerun")
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    results = []
    for m in (2, 3):
        x = F(1, m + 1)
        for d in (x - F(1, 24), x, x + F(1, 24), F(1)):
            results.append(discover(m, d))
    payload = json.dumps(results, separators=(",", ":")).encode()
    (out / "threshold.json.gz").write_bytes(gzip.compress(payload, mtime=0))
