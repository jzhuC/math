"""Standalone exact checker for the repeated-copy LPs. Python 3.10+."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
DESIGN = "0705475d498ab19ef2e065e88579e3cf2c21f3dc1d2e69582a521157e92ecbeb"


def ensure(condition, *detail):
    if not condition:
        raise ValueError(detail)


def triples(m):
    return [(1 << (2 + 3 * i), 1 << (3 + 3 * i), 1 << (4 + 3 * i)) for i in range(m)]


def close(m):
    """Saturate the literal FDs on every labeled subset without any
    identification of permutation orbits."""
    rules = []
    for h, k, p in triples(m):
        rules.extend([(h | k, 3), (h | 1, p), (h | 2, p), (k | 3, p)])
    table = []
    for a in range(1 << (2 + 3 * m)):
        while True:
            old = a
            for premise, head in rules:
                if premise & a == premise:
                    a |= head
            if old == a:
                break
        table.append(a)
    return table


def caps(h, k, p, d):
    return {
        h: 2,
        k | 1: 4,
        k | 2: 4,
        3: 3,
        k | p: 5 - d,
        h | k | 3: 5,
        h | 1 | p: 5,
        h | 2 | p: 5,
        k | 3 | p: 5,
    }


def primal(record, closure):
    m = record["m"]
    d = F(record["delta"])
    f = list(map(F, record["primal"]))
    denominator = lcm(*(v.denominator for v in f))
    values = [int(v * denominator) for v in f]
    n = 2 + 3 * m
    size = 1 << n
    full = size - 1
    ensure(len(f) == size and f[0] == 0, "primal shape")
    # Stronger than just elemental monotonicity. Check all one-bit steps.
    for a in range(size):
        ensure(values[a] == values[closure[a]], "FD", a)
        unused = [1 << j for j in range(n) if not a >> j & 1]
        for x in unused:
            ensure(values[a | x] >= values[a], "monotonicity", x, a)
        for x, y in combinations(unused, 2):
            ensure(values[a | x] + values[a | y] >= values[a] + values[a | x | y], "CMI", x, y, a)
    sub = F(0)
    for i, (h, k, p) in enumerate(triples(m)):
        for s, b in caps(h, k, p, d).items():
            ensure(f[s] <= b, "guard or input", s, b)
        # All 32 entries of the marginal must match the first copy.
        for mask in range(32):
            other = (mask & 3) | ((mask & 28) << (3 * i))
            ensure(f[mask] == f[other], "marginal", i, mask)
        sub += f[h | k | p | 3] - f[3]
    ensure(sub == f[full] - f[3], "copy equality")
    ensure(f[19] == F(record["value"]), "primal objective")
    return f[19]


def dual_term(tag, m):
    """Return (linear expression, intercept, slope) for a raw <= row."""
    n = 2 + 3 * m
    allmask = (1 << n) - 1
    singles = {1 << i for i in range(n)}
    name, *args = tag
    ensure(all(type(i) is int for i in args), "non-integer label")
    if name == "cap":
        (mask,) = args
        limits = caps(4, 8, 16, 0)
        ensure(mask in limits, "invalid cap")
        return [(mask, 1)], limits[mask], -int(mask == 24)
    if name == "final":
        (s,) = args
        ensure(s in singles, "invalid increment")
        return [(allmask ^ s, 1), (allmask, -1)], 0, 0
    if name == "cmi":
        i, j, given = args
        ensure(
            i in singles
            and j in singles
            and i != j
            and 0 <= given <= allmask
            and not ((i | j) & given),
            "invalid CMI",
        )
        return [(given, 1), (given | i | j, 1), (given | i, -1), (given | j, -1)], 0, 0
    ensure(name == "copy", "unknown term")
    (s,) = args
    ensure(s in (-1, 1), "sign")
    rows = [(allmask, -s), (3, -(m - 1) * s)]
    rows.extend((3 | h | k | p, s) for h, k, p in triples(m))
    return rows, 0, 0


def permute(s, swap, index):
    """Relabel a single coordinate. No orbit representatives are used."""
    result = 0
    for i in range(2 + 3 * len(index)):
        if s >> i & 1:
            if i <= 1:
                destination = i ^ swap
            else:
                row, offset = divmod(i - 2, 3)
                destination = 2 + 3 * index[row] + offset
            result |= 1 << destination
    return result


def dual(record, closure):
    m = record["m"]
    d = F(record["delta"])
    raw = defaultdict(F)
    intercept = slope = F(0)
    for tag, mult in record["dual"]:
        w = F(mult)
        ensure(w > 0, "nonpositive dual coefficient", tag)
        entries, b, s = dual_term(tag, m)
        for mask, c in entries:
            raw[mask] += w * c
        intercept += b * w
        slope += s * w
    # The objective is the same for all m marginals. Hence summing its
    # transforms suffices for arbitrary feasible, possibly asymmetric LPs.
    raw[19] -= 1
    summed = defaultdict(F)
    for xy, perm in product((0, 1), permutations(range(m))):
        for mask, x in raw.items():
            same = closure[permute(mask, xy, perm)]
            if same:
                summed[same] += x
    ensure(not any(summed.values()), "orbit sum failed to cancel on labeled subsets")
    ensure(intercept + slope * d == F(record["value"]), "dual objective")
    return intercept, slope


def threshold_profile(m):
    """Independent construction from the two terms of the threshold proof.

    For the L2 term take binary coordinates X,Y and two private bits
    A_i,B_i for each triple. Use H_i=P_i=(A_i,B_i) and
    K_i=(X+A_i,Y+B_i). Thus, conditionally on XY, the triples are
    independent. Compute the binary dimensions directly by elimination.
    """
    mapping = {1: (1,), 2: (2,)}
    for i, (h, k, p) in enumerate(triples(m)):
        a = 1 << (2 + 2 * i)
        b = a << 1
        mapping[h] = mapping[p] = (a, b)
        mapping[k] = (1 ^ a, 2 ^ b)

    def linear(mask):
        pivots = {}
        for attr, words in mapping.items():
            if mask & attr:
                for v in words:
                    while v and v.bit_length() in pivots:
                        v ^= pivots[v.bit_length()]
                    if v:
                        pivots[v.bit_length()] = v
        return len(pivots)

    def synthetic(mask):
        C = m + 3
        q = v = w = z = 0
        forced = (mask & 3) == 3
        for h, k, p in triples(m):
            q += bool(mask & (h | k | p))
            v += bool(mask & k)
            w += (mask & (h | p)) == (h | p)
            z += (mask & (k | p)) == (k | p)
            forced |= (mask & (h | k)) == (h | k)
        if forced:
            correction = 0
        elif mask & 3:
            correction = F(max(3 - v - 2 * z, 0), 2)
        elif v:
            correction = max(3 - v - z, 0)
        else:
            correction = C - w
        return C + 2 * q - correction

    x = F(1, m + 1)
    record = dict(
        m=m,
        delta=x,
        value=5,
        primal=[x * synthetic(i) + (1 - x) * linear(i) for i in range(1 << (2 + 3 * m))],
    )
    ensure(primal(record, close(m)) == 5, "threshold construction")
    ensure([record["primal"][j] for j in (4, 9, 10, 3, 24)] == [2, 4, 4, 3, 5 - x], "tight costs")


def family(rows):
    expected = {2: (F(7, 24), F(1, 3), F(3, 8), F(1)), 3: (F(5, 24), F(1, 4), F(7, 24), F(1))}
    ensure(len(rows) == 8, "expected eight points")
    summary = []
    tested = {}
    for rec in rows:
        m = rec["m"]
        ensure(type(m) is int and m in expected, "m")
        d = F(rec["delta"])
        ensure(d in expected[m] and (m, d) not in tested, "parameter")
        C = close(m)
        v = primal(rec, C)
        a, b = dual(rec, C)
        threshold = F(1, m + 1)
        ensure(v <= 5 and ((v == 5) == (d <= threshold)), "threshold", m, d)
        tested[m, d] = (v, a, b)
        summary.append(
            dict(
                m=m,
                delta=str(d),
                threshold=str(threshold),
                P_m=str(v),
                gap_to_five=str(5 - v),
                cap_intercept=str(a),
                cap_slope=str(b),
                labeled_coordinates=len(C),
                dual_terms=len(rec["dual"]),
            )
        )
    for m, domain in expected.items():
        x = F(1, m + 1)
        end = F(93, 19) if m == 2 else F(137, 28)
        ensure(tested[m, x][0] == 5 and tested[m, 1][0] == end, "endpoint")
        b = (end - 5) / (1 - x)
        a = 5 - b * x
        # The dual at the interior point gives an affine bound. Check that it
        # interpolates exactly between the two endpoint primal optima.
        ensure(tested[m, domain[2]][1:] == (a, b) and b < 0, "interpolation")
        threshold_profile(m)
        for d in domain:
            ensure(tested[m, d][0] == min(F(5), a + b * d), "piecewise affine curve")
    return summary


def tamper(rows):
    # Exercise primal and dual checks separately. They need no solver.
    count = 0
    for m in (2, 3):
        original = next(r for r in rows if r["m"] == m and F(r["delta"]) == F(1, m + 1) + F(1, 24))
        C = close(m)
        trial = []
        r = deepcopy(original)
        r["primal"][-1] = "0"
        trial.append((primal, r))
        r = deepcopy(original)
        r["dual"] = r["dual"][1:]
        trial.append((dual, r))
        r = deepcopy(original)
        r["dual"][0][1] = "-1"
        trial.append((dual, r))
        r = deepcopy(original)
        r["delta"] = "1/2"
        trial.append((dual, r))
        for verifier, mod in trial:
            try:
                verifier(mod, C)
            except ValueError:
                count += 1
            else:
                raise ValueError("accepted altered witness", m)
    return count


def check(folder, export=False):
    ensure(
        hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == DESIGN, "changed design"
    )
    records = json.loads(gzip.decompress((folder / "threshold.json.gz").read_bytes()))
    rows = family(records)
    rejected = tamper(records)
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path = folder / "threshold.csv"
    if export:
        path.write_text(stream.getvalue())
    ensure(path.read_text() == stream.getvalue(), "summary disagreement")
    print(
        "PASS 8 primal/dual certificates, 2 threshold constructions, 2 affine continuations and",
        rejected,
        "negative tests",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "results")
    parser.add_argument("--export", action="store_true", help="write the verified CSV to --out")
    args = parser.parse_args()
    check(args.out, args.export)
