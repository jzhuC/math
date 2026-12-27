"""Reference evaluator for the uniform seven-variable query.

Rows are tuples ordered exactly as the following scopes:
ABH BKX BKY AXY BKP HKXY HXP HYP KXYP. Names A,B in the paper here.
Sets/dictionaries give expected linear work for a fixed number of operations.
Use sorted indexes for deterministic polylogarithmic overhead.
The projection here keeps A, B, X, Y and P. BKP can have a larger budget.
"""

from collections import defaultdict
from itertools import product

from small_exact import ensure

SCOPES = ("ABH", "BKX", "BKY", "AXY", "BKP", "HKXY", "HXP", "HYP", "KXYP")
RULES = [("HKXY", "HK", "XY"), ("HXP", "HX", "P"), ("HYP", "HY", "P"), ("KXYP", "KXY", "P")]


def index(rows, n=1):
    d = defaultdict(set)
    for r in rows:
        d[r[:n]].add(r[n:])
    return d


def fd_index(rows, n):
    d = {}
    for r in rows:
        k, v = r[:n], r[n:]
        if d.setdefault(k, v) != v:
            raise ValueError("data violate a guarded FD", k)
    return d


def shorter_intersection(left, right, counter):
    if len(left) > len(right):
        left, right = right, left
    counter["intersection_scans"] += len(left)
    for v in left:
        if v in right:
            yield v


def precompute(R, counter):
    hxy = fd_index(R["HKXY"], 2)
    hx = fd_index(R["HXP"], 2)
    hy = fd_index(R["HYP"], 2)
    kp = fd_index(R["KXYP"], 3)
    W = {}
    for (h, k), (x, y) in hxy.items():
        p = kp.get((k, x, y))
        if p is not None and hx.get((h, x)) == hy.get((h, y)) == p:
            W[h, k] = (x, y, p[0])
    HK = defaultdict(set)
    BK = defaultdict(set)
    BH = set()
    for h, k in W:
        HK[h].add(k)
    for b, k, x in R["BKX"]:
        BK[b].add(k)
    for a, b, h in R["ABH"]:
        BH.add((b, h))
    # Triangle enumeration by smaller list, on each distinct (b,h)
    T = defaultdict(list)
    for b, h in BH:
        for k in shorter_intersection(HK[h], BK[b], counter):
            x, y, p = W[h, k]
            if (b, k, x) in R["BKX"] and (b, k, y) in R["BKY"] and (b, k, p) in R["BKP"]:
                T[b, h].append((k, x, y, p))
    counter.update(prejoined=len(W), triangle_rows=sum(map(len, T.values())))
    L = {a: set(vs) for (a,), vs in index(R["AXY"]).items()}
    return W, HK, BK, T, L


def plans(R):
    """Projection onto ABXYP, with indexed sets in the prototype."""
    cnt = defaultdict(int)
    _, _, _, paths, lists = precompute(R, cnt)
    maps = defaultdict(dict)
    for bh, records in paths.items():
        for k, x, y, p in records:
            ensure(maps[bh].setdefault((x, y), p) == p)
    ans = set()
    for a, b, h in R["ABH"]:
        F = maps[b, h]
        for xy in shorter_intersection(F, lists.get(a, set()), cnt):
            ans.add((a, b, *xy, F[xy]))
    return ans, dict(cnt)


def random_instance(rng, i):
    # X and Y contain a value from which h can recover P, but values are
    # also allowed to collide. Deduplicate or skip conflicts on KXY.
    R = {s: set() for s in SCOPES}
    A, B, H, K = (range(rng.randint(2, 6)) for _ in range(4))
    used = {}
    pot = list(product(H, K))
    rng.shuffle(pot)
    for h, k in pot:
        p = (h + k) % 2 if i % 2 else (h % 2)
        x = (p + 2 * rng.randint(0, 1)) if i % 3 else (h + k) % 2
        y = (p + 2 * rng.randint(0, 2)) if i % 3 else x
        keys = [("KXY", k, x, y), ("HX", h, x), ("HY", h, y)]
        if any(used.get(v, p) != p for v in keys) or rng.random() < 0.1:
            continue
        for u in keys:
            used[u] = p
        row = dict(H=h, K=k, P=p, X=x, Y=y)
        for e in SCOPES[5:]:
            if rng.random() < 0.96:
                R[e].add(tuple(row[v] for v in e))
        for b in B:
            for e in ["BKX", "BKY", "BKP"]:
                if rng.random() < 0.81:
                    R[e].add((b, k, row[e[-1]]))
        for a in A:
            if rng.random() < 0.7:
                R["AXY"].add((a, x, y))
    for t in product(A, B, H):
        if rng.random() < 0.6:
            R["ABH"].add(t)
    return R


def saturated(m):
    """A direct-product instance tight for the intermediate exponent.
    M=m^3, A,B,H have m values, K=Y has m^2 values, X=P are constant."""
    return dict(
        ABH=set(product(range(m), repeat=3)),
        BKX=set(product(range(m), range(m * m), [0])),
        BKY={(b, k, k) for b, k in product(range(m), range(m * m))},
        AXY=set(product(range(m), [0], range(m * m))),
        BKP=set(product(range(m), range(m * m), [0])),
        HKXY={(h, k, 0, k) for h, k in product(range(m), range(m * m))},
        HXP=set(product(range(m), [0], [0])),
        HYP=set(product(range(m), range(m * m), [0])),
        KXYP={(k, 0, k, 0) for k in range(m * m)},
    )
