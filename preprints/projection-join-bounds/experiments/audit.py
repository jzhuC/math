"""Independent exact primal/dual replay of the cycle and path experiment.

This verifier uses Python's standard library. The optional --sqlite switch
rebuilds all finite instances. Runtime values are observations. Only their
aggregations and consistency can be replayed.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
PROTOCOL = "64008da149f387d00947d2a2c93dea0d5bed68b333fff0d6f2f12ac6930e7e9d"


def require(ok, *context):
    if not ok:
        raise ValueError(context)


def domain():
    return list(product(range(3, 8), ("cycle", "path"), (2, 4), ("L", "H", "M")))


def key(case):
    k, shape, q, mode = case
    return f"{shape[0]}{k}-{q}-{mode}"


def confirm_inputs(row, case, sqlite):
    k, shape, q, mode = case
    require(row["case"] == list(case), case)
    # In L all full rows have distinct output. In H, odd cycles and paths
    # lose q^2 hidden witnesses per output. The two tags never intersect.
    low = int(mode != "H")
    high = int(mode != "L")
    L = low * q ** (k + int(shape == "path" and k % 2 == 1))
    H = high * q ** (2 * ((k + 1) // 2))
    edge = (low + high) * q * q
    guard = low * q ** (k - 1) + H
    size_list = [edge] * (k - 1 + int(shape == "cycle")) + [guard]
    facts = dict(full=L + H, answers=L + H // (q ** (2 * (k % 2))), counts=size_list)
    require(row["finite"] == facts, case, facts, row["finite"])
    if sqlite:
        from workload import materialize

        require(materialize(case) == facts, case, "SQLite")
    output = "abcdefg"[:k]
    pairs = [a + b for a, b in zip(output, output[1:])]
    if shape == "cycle":
        pairs.insert(0, "za")
    D = "z" + output[1:-1]
    c = (edge - 1).bit_length()
    g = (guard - 1).bit_length()
    expected = dict(
        vars="z" + output,
        out=output,
        caps=[[s, c] for s in pairs] + [[D + output[-1], g]],
        fds=[[D, output[-1]]],
    )
    require(row["model"] == expected, case, expected)
    return expected, c, g


def masks(m):
    names = m["vars"]

    def mask(s):
        return sum(1 << names.index(v) for v in s)

    return (
        [(mask(e), b) for e, b in m["caps"]],
        mask(m["fds"][0][0]),
        mask(m["out"][-1]),
        mask(m["out"]),
    )


def verify_cover(m, kind, proof):
    # For ordinary AGM, supports are target singletons. For the compact
    # program only the last visible support additionally includes z.
    caps, D, last, O = masks(m)
    supports = [1 << i for i in range(0 if kind == "full" else 1, len(m["vars"]))]
    if kind == "packing":
        supports[-1] |= 1
        require(proof["supports"] == supports, kind, "supports")
    weights = list(map(F, proof["primal"]))
    require(len(weights) == len(supports) and min(weights) >= 0, kind, "packing signs")

    def charge(e):
        return sum(v for s, v in zip(supports, weights, strict=True) if s & e)

    require(all(charge(e) <= b for e, b in caps), kind, "cap")
    if kind == "packing":
        require(charge(D) == charge(D | last) and charge(O) == sum(weights), kind, "FD")
    price = [F(0)] * len(supports)
    cost = F(0)
    for (tag, j), mult in proof["dual"]:
        w = F(mult)
        require(w > 0 and type(j) is int, kind, "price")
        if tag == "cap":
            require(0 <= j < len(caps), kind, "atom")
            e, b = caps[j]
            cost += w * b
            for i, s in enumerate(supports):
                if s & e:
                    price[i] += w
        else:
            require(tag == "nonneg" and 1 <= j <= len(supports), kind, "nonneg")
            price[j - 1] -= w
    require(
        all(a == 1 for a in price) and F(proof["value"]) == sum(weights) == cost, kind, "duality"
    )
    return cost


def verify_shannon(m, proof):
    caps, D, last, O = masks(m)
    n = len(m["vars"])
    t = (1 << n) - 1
    h = [F(0), *map(F, proof["primal"])]
    require(
        len(h) == t + 1 and h[D] == h[D | last] and all(h[e] <= b for e, b in caps),
        "Shannon FD/size",
    )
    singles = [1 << i for i in range(n)]
    for a in singles:
        require(h[t] >= h[t ^ a], "monotone")
    for a, b in combinations(singles, 2):
        for s in range(t + 1):
            if not s & (a | b):
                require(h[s | a] + h[s | b] >= h[s] + h[s | a | b], "Shannon submodularity")
    d = defaultdict(F)
    cost = F(0)
    for tag, mult in proof["dual"]:
        name, *index = tag
        w = F(mult)
        require(w > 0 and all(type(x) is int for x in index), "dual sign")
        if name == "cap":
            (i,) = index
            require(0 <= i < len(caps), "atom index")
            e, b = caps[i]
            d[e] += w
            cost += w * b
        elif name == "fd":
            require(index == [0], "fd index")
            d[D | last] += w
            d[D] -= w
        elif name == "mono":
            (v,) = index
            require(v in singles, "final increment")
            d[t ^ v] += w
            d[t] -= w
        else:
            require(name == "cmi", "incorrect CMI tag")
            a, b, s = index
            require(
                a in singles and b in singles and a != b and 0 <= s <= t and not s & (a | b), "CMI"
            )
            d[s] += w
            d[s | a | b] += w
            d[s | a] -= w
            d[s | b] -= w
    require(all(d[s] == int(s == O) for s in range(1, t + 1)), "dual identity")
    require(cost == h[O] == F(proof["value"]), "Shannon optimum")
    return cost


def scalar_lower(m, k, shape, c, g):
    # Each witness is a nonnegative linear combination of maxima of
    # subset sums. Such functions are monotone and fractionally subadditive.
    caps, D, last, O = masks(m)
    odd = sum(1 << j for j in range(1, k + 1, 2))
    even_plus_z = (1 << (k + 1)) - 1 - odd
    paths = (k + 1) // 2

    def parity(s):
        return max((s & odd).bit_count(), (s & even_plus_z).bit_count())

    def odd_blocks(s):
        # For odd k the terminal block is seen at both xk and z.
        if k % 2 and s & 1:
            s |= last
        return (s & odd).bit_count()

    def half_packing(s):
        return (s & O).bit_count() + int(bool(s & 1) and not s & last)

    if k % 2 == 0 or shape == "path":
        f = lambda s: c * odd_blocks(s)
        goal = c * paths
    else:
        delta = g - (k // 2) * c
        require(0 <= delta <= c, "guard interval")
        f = lambda s: F(c - delta, 2) * half_packing(s) + delta * parity(s)
        goal = F(paths * c + g, 2)
    for s in range(1 << (k + 1)):
        if s & D == D:
            require(f(s | last) == f(s), "closure", s)
    require(all(f(e) <= b for e, b in caps) and f(O) == goal, "scalar lower")
    # Upper proof 1. Cover the visible path by consecutive disjoint pairs
    # and one additional edge for a leftover vertex.
    weights = [(3 << i, F(1)) for i in range(1, k, 2)]
    if k % 2:
        weights.append((3 << (k - 1), F(1)))
    # Upper proof 2. Cover z x1 ... x(k-1) and use the FD afterwards.
    if k % 2 and shape == "cycle":
        weights = [(e, F(1, 2)) for e in [caps[-1][0], 3, *(3 << i for i in range(1, k, 2))]]
    coverage = sum(w * dict(caps)[e] for e, w in weights)
    target = 0
    for v in (1 << x for x in range(k + 1)):
        if sum(w for e, w in weights if v & e) >= 1:
            target |= v
    if target & D == D:
        target |= last
    require(coverage == goal and target & O == O, "scalar upper")
    return goal


def data(folder, sqlite=False):
    require(
        hashlib.sha256((ROOT / "PROTOCOL.md").read_bytes()).hexdigest() == PROTOCOL,
        "protocol digest",
    )
    meta = json.loads((folder / "environment.json").read_text())
    require(meta["protocol_sha256"] == PROTOCOL, "results digest")
    packed = json.loads(gzip.decompress((folder / "witnesses.json.gz").read_bytes()))
    records = []
    for case, row in zip(domain(), packed, strict=True):
        m, c, g = confirm_inputs(row, case, sqlite)
        k, shape, q, mode = case
        full = verify_cover(m, "full", row["full"])
        vis = verify_cover(m, "visible", row["visible"])
        base = scalar_lower(m, k, shape, c, g)
        sh = verify_shannon(m, row["shannon"])
        pack = verify_cover(m, "packing", row["packing"])
        theory = F(k * c, 2) if shape == "cycle" else c * ((k + 1) // 2)
        require(pack == sh == theory and pack <= base <= min(full, vis), case, "comparison")
        count = row["finite"]["answers"]
        require(count**pack.denominator <= 1 << pack.numerator, case, "unsafe bound")
        if mode == "L":
            require(count**pack.denominator == 1 << pack.numerator, case, "low slice not tight")

        def ratio(rate, count=count):
            return f"{2 ** float(rate) / count:.8f}"

        records.append(
            dict(
                case=key(case),
                shape=shape,
                k=k,
                q=q,
                slice=mode,
                binary_size=row["finite"]["counts"][0],
                guard_size=row["finite"]["counts"][-1],
                binary_bits=c,
                guard_bits=g,
                join_rows=row["finite"]["full"],
                answers=count,
                visible_agm=str(vis),
                full_agm=str(full),
                recursive_agm_fd=str(base),
                shannon=str(sh),
                packing=str(pack),
                gain_bits=str(base - sh),
                baseline_over_actual=ratio(base),
                packing_over_actual=ratio(pack),
            )
        )
    return records


def timing_table(folder):
    expected = {
        (key(case), t, m) for case in domain() for t in range(1, 6) for m in ("shannon", "packing")
    }
    seen = set()
    groups = defaultdict(list)
    with (folder / "times.csv").open(newline="") as fh:
        samples = list(csv.DictReader(fh))
    cases = {key(c): (j, *c[:2]) for j, c in enumerate(domain())}
    for t in samples:
        who = t["case"]
        trial = int(t["trial"])
        method = t["method"]
        ix = (who, trial, method)
        require(ix not in seen and ix in expected, "timing keys")
        seen.add(ix)
        i, k, shape = cases[who]
        edges = k + int(shape == "cycle")
        n = k + 1
        dimensions = (
            (2**n - 1, edges + 1 + n + comb(n, 2) * 2 ** (n - 2))
            if method == "shannon"
            else (k, edges + k)
        )
        require(dimensions == (int(t["columns"]), int(t["rows"])), "LP dimensions")
        require(
            int(t["order"]) == 1 + (int(method == "shannon") ^ ((trial + i) % 2)), "method order"
        )
        vals = [int(t[s]) for s in ("construct_solve_ns", "reconstruct_check_ns")]
        require(min(vals) > 0, "timing signs")
        groups[k, method].append(vals)
    require(seen == expected, "missing repetitions")
    summary = []
    for (k, meth), samples in sorted(groups.items()):
        t, r = zip(*samples)
        summary.append(
            dict(
                k=k,
                method=meth,
                samples=len(t),
                construct_solve_ms=round(median(t) / 1e6, 4),
                reconstruct_check_ms=round(median(r) / 1e6, 4),
            )
        )
    return summary


def group_table(rows):
    ans = []
    for shape in ("cycle", "path"):
        for par in ("odd", "even"):
            for group in "LHM":
                local = [
                    x
                    for x in rows
                    if x["shape"] == shape
                    and (x["k"] % 2 == 1) == (par == "odd")
                    and x["slice"] == group
                ]
                d = Counter(F(x["gain_bits"]) for x in local)
                ans.append(
                    dict(
                        shape=shape,
                        parity=par,
                        configuration=group,
                        cases=len(local),
                        improved=sum(n for v, n in d.items() if v > 0),
                        ties=d[0],
                        gain_bits_histogram={str(val): n for val, n in sorted(d.items())},
                        median_packing_over_actual=round(
                            median(float(r["packing_over_actual"]) for r in local), 6
                        ),
                        median_baseline_over_actual=round(
                            median(float(r["baseline_over_actual"]) for r in local), 6
                        ),
                    )
                )
    return ans


def formatted(rows):
    target = io.StringIO()
    writer = csv.DictWriter(target, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return target.getvalue()


def summarized(records, timings):
    return dict(
        total=len(records),
        strict=sum(F(r["gain_bits"]) > 0 for r in records),
        ties=sum(F(r["gain_bits"]) == 0 for r in records),
        gain_bits_histogram=dict(sorted(Counter(r["gain_bits"] for r in records).items())),
        groups=group_table(records),
        timings=timings,
    )


def write_summary(folder):
    records = data(folder)
    timings = timing_table(folder)
    (folder / "instances.csv").write_text(formatted(records))
    (folder / "summary.json").write_text(json.dumps(summarized(records, timings), indent=2) + "\n")


def audit(folder, sqlite=False):
    records = data(folder, sqlite)
    timings = timing_table(folder)
    summary = summarized(records, timings)
    require(formatted(records) == (folder / "instances.csv").read_text(), "exported rows")
    require(summary == json.loads((folder / "summary.json").read_text()), "exported summary")
    print(
        "PASS 60 full Shannon, 60 compact, 120 single-step AGM certificates and 60 recursive bounds"
    )
    print("Strict gains vs recursive AGM-FD:", summary["strict"], "ties:", summary["ties"])
    if sqlite:
        print("PASS 60 SQLite natural joins and distinct counts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    parser.add_argument("--sqlite", action="store_true")
    args = parser.parse_args()
    audit(args.out, args.sqlite)
