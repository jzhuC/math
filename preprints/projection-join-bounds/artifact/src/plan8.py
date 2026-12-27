"""Q8 has a strict gap and admits worst-case optimal evaluation.
Extra numerical checks at the equal caps use the common-table logarithm.
The paper uses N with M=N^5, so multiply these exponents by five.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random

from grid import BINARY, intervals
from plan7 import SCOPES, plans, random_instance, saturated
from small_exact import FD5, ROOT, W, ensure, profile, respects


def proof():
    cert = json.loads((ROOT / "certificates/eight_shannon.json").read_text())
    m = cert["model"]
    ensure(m["vars"] == "ABCHKXYP" and m["out"] == "ABCXYP")
    ensure(set((e, b) for e, b in m["caps"]) == {(e, 5) for e in (*SCOPES, "CAP", "CBXY")})
    ensure(m["fds"] == [["HK", "XY"], ["HX", "P"], ["HY", "P"], ["KXY", "P"]])
    ensure(F(cert["value"]) / 5 == F(9, 5))
    # Cost coordinates H, KX, KY, KP, XY, P, D for a profile of HKXYP
    coords = [1, 6, 10, 18, 12, 16, 28]

    def row(rank):
        ensure(respects(rank, FD5) and rank[31] == rank[28] == rank[3])
        return [rank[i] for i in coords]

    def evaluate(a, b, c, r):
        H, KX, KY, KP, XY, P, D = r
        return [a + b + H, b + KX, b + KY, b + KP, a + XY, D, a + c + P, b + c + XY], a + b + c + D

    charges, value = evaluate(2, 1, 1, row(W))
    ensure(max(charges) == 5 and value == 9)
    ensure((F(8, 5) + 2) / 2 == F(9, 5) and (F(68, 43) + 2) / 2 == F(77, 43))
    # The eight budget weights count private sources 23 times each.
    # For core terms they give 2*(3H+KX+KY+KP+2XY)+12*(XY+P)+D.
    dual = [6, 2, 2, 2, 5, 1, 12, 11]
    lin = [3, 1, 1, 1, 2, 0, -5]
    for j in range(10):
        vec = [int(i == j) for i in range(10)]
        costs, Fout = evaluate(*vec[:3], vec[3:])
        slack = sum(w * x for w, x in zip(dual, costs)) - 23 * Fout
        H, KX, KY, KP, XY, P, D = vec[3:]
        ensure(slack == 2 * sum(w * x for w, x in zip(lin, vec[3:])) + 12 * (XY + P - D))
    blocks = BINARY[:2] + [[[], [1], [1], [1], []], [[1], [2, 4], [3], [3, 4], [2]]]
    rows = [row(profile(v)) for v in blocks]
    r = [sum(a * b for a, b in zip([1, 3, 2, 2], c)) for c in zip(*rows)]
    costs, value = evaluate(9, 4, 5, r)
    ensure(costs == [23] * 8 and value == sum(dual) == 41)
    costs, value = evaluate(2, 1, 1, rows[-1])
    ensure(max(costs) == 4 and value == 7 and F(7, 4) > F(5, 3))
    # Grid insertion. The old FDs hold by Lemma 6.1. We only need the
    # upper bound h(P)<=a from |P|<=2q, even after expurgation.
    grid_weight = F(1, 9000)
    gains = []
    for a, L, e in product(*intervals(32, 256)):
        w = grid_weight
        v = [
            (1 - (6 * e + 5) * w) / 23,
            (6 - (23 * a - 10 * e - 16) * w) / 46,
            (2 - (23 * L - 23 * a + 35 * e - 13) * w) / 23,
            (2 + (11 * e - 10) * w) / 23,
            w,
        ]
        s = (9 + (1 - 8 * e) * w) / 23
        t = (4 + (3 - e) * w) / 23
        u = (5 - (7 * e + 2) * w) / 23
        ensure(min(*v, s, t, u) > 0)
        local = rows + [[a, L + a / 2, L + a / 2, L + a - 1, L + e, a, L + a]]
        r = [sum(x * y for x, y in zip(v, col)) for col in zip(*local)]
        costs, value = evaluate(s, t, u, r)
        gain = (2 - 16 * e) * w / 23
        ensure(costs == [1] * 8 and value == F(41, 23) + gain)
        ensure(gain > F(1, 500000))
        gains.append(gain)
    ensure(F(41, 23) + max(gains) < F(77, 43) < F(9, 5))
    return dict(
        Shannon="9/5",
        linear="41/23",
        linear_dual=dual,
        grid_n=32,
        grid_weight=str(grid_weight),
        verified_gain=str(min(gains)),
        gain_strictly_above="1/500000",
        entropy_upper="77/43",
        core_algorithm="5/3",
        finite_product_lower="7/4",
    )


def plan8(R):
    core, _ = plans(R)
    left = defaultdict(set)
    right = defaultdict(set)
    for c, a, p in R["CAP"]:
        left[a, p].add(c)
    for c, b, x, y in R["CBXY"]:
        right[b, x, y].add(c)
    answer = set()
    scans = 0
    for a, b, x, y, p in core:
        smaller, larger = left[a, p], right[b, x, y]
        if len(smaller) > len(larger):
            smaller, larger = larger, smaller
        scans += len(smaller)
        for c in smaller:
            if c in larger:
                answer.add((a, b, c, x, y, p))
    return answer, scans


def prefix_db(R):
    """The rearranged input has exactly the predicted number of answers."""
    T = dict(R)
    for e in ("CAP", "CBXY"):
        cnt = defaultdict(int)
        for r in R[e]:
            cnt[r[1:]] += 1
        T[e] = {(i, *v) for v, q in cnt.items() for i in range(q)}
        ensure(len(T[e]) == len(R[e]))
    return T


def ordinary(R):
    # Full natural join before any projection. No FD lookups or list scans.
    order = ["HKXY", "KXYP", "HXP", "HYP", "BKX", "BKY", "BKP", "ABH", "AXY", "CAP", "CBXY"]
    names = ""
    rows = {()}
    for s in order:
        keep = [i for i, x in enumerate(s) if x not in names]
        shared = [x for x in s if x in names]
        ix = defaultdict(list)
        for w in R[s]:
            ix[tuple(w[s.index(x)] for x in shared)].append(tuple(w[i] for i in keep))
        rows = {u + v for u in rows for v in ix[tuple(u[names.index(x)] for x in shared)]}
        names += "".join(s[i] for i in keep)
    return {tuple(row[names.index(v)] for v in "ABCXYP") for row in rows}


def product_lower(n):
    # h,v,w independent over Z_n; K=(v,w), X=h+v, Y=(X,w), P=v.
    # A has n^2 values, B and C have n each. Every output is visible.
    R = {s: set() for s in (*SCOPES, "CAP", "CBXY")}
    for h, v, w, a, b, c in product(range(n), range(n), range(n), range(n * n), range(n), range(n)):
        x = (h + v) % n
        d = dict(H=h, K=(v, w), X=x, Y=(x, w), P=v, A=a, B=b, C=c)
        for s in R:
            R[s].add(tuple(d[j] for j in s))
    return R


def run():
    rng = Random(8122026)
    cases = 0
    output = 0
    scanned = 0
    for i in range(200):
        R = random_instance(rng, i)
        for s in ["CAP", "CBXY"]:
            R[s] = {
                (c, *u)
                for c in range(4)
                for u in product(*[range(6) for j in s[1:]])
                if rng.randrange(8) < 3
            }
        data, cost = plan8(R)
        ensure(data == ordinary(R) and cost == len(ordinary(prefix_db(R))) and len(data) <= cost)
        cases += 1
        output += len(data)
        scanned += cost
    checks = []
    for n in [2, 3, 4]:
        R = product_lower(n)
        ans, cost = plan8(R)
        ensure(
            max(map(len, R.values())) == n**4 and len(ans) == cost == n**7 and ans == ordinary(R)
        )
        checks.append(dict(n=n, M=n**4, output=n**7))
    R = saturated(3)
    R["CAP"] = {(0, a, 0) for a in range(3)}
    R["CBXY"] = {(1, b, 0, y) for b in range(3) for y in range(9)}
    empty, cost = plan8(R)
    ensure(not empty and cost == 81 and len(ordinary(prefix_db(R))) == 81)
    return dict(
        certified=proof(),
        tests=dict(
            cases=cases,
            original_distinct=output,
            prefix_distinct=scanned,
            attained_scan_bound=cases,
            disjoint_scan=cost,
            disjoint_output=0,
            products=checks,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
