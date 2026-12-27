"""Independent audit of finite claims in the conference paper. Python 3.10+.
Run with -BSO. Does not import the discovery solver or the LP generator.
The tests do not infer limit theorems from finite examples.
"""

import argparse
import json
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations, zip_longest
from pathlib import Path

from grid import trial, verify_grid
from hierarchy import check as check_affine
from hierarchy import local_slacks, twice_local
from plan8 import run as run_eight
from shannon_witness import verify as check_dual
from small_exact import FD5, ROOT, W, ensure, four_cuts, profile, respects, small_four
from verify import exact_lp, shannon, symmetric_form

PAPER = ROOT.parent / "paper"
SCOPE = "HKXYP"
TABLES = {
    "five": ["H", "KX", "KY", "XY", "KP"],
    "seven": ["ABH", "BKX", "BKY", "AXY", "BKP"],
    "eight": ["ABH", "BKX", "BKY", "AXY", "BKP", "CAP", "CBXY"],
}
GUARDS = ["HKXY", "HXP", "HYP", "KXYP"]


def read(p):
    return json.loads(p.read_text())


def limits(name, delta):
    if name == "five":
        a = [2, 4, 4, 3, 5 - delta]
    else:
        a = [5, 5, 5, 5, 6 - delta] + ([5, 5] if name == "eight" else [])
    return dict(zip(TABLES[name] + GUARDS, a + [5] * 4, strict=True))


def mask(s):
    return sum(1 << SCOPE.index(x) for x in set(s) & set(SCOPE))


def costs(rank, src, scope):
    return rank[mask(scope)] + sum(w for x, w in zip("ABC", src) if x in scope)


def validate_profile(name, rank, src, delta, value):
    ensure(respects(rank, FD5) and rank[28] == rank[31], name)
    ensure(len(src) == {"five": 0, "seven": 2, "eight": 3}[name] and all(x >= 0 for x in src))
    for e, b in limits(name, delta).items():
        ensure(costs(rank, src, e) <= b, name, e, costs(rank, src, e), b)
    ensure(rank[28] + sum(src) == value, name, delta, value)


def check_models(folder):
    for name, value in [("five", 5), ("seven", 8), ("eight", 9), ("packing", 6)]:
        model = read(ROOT / "examples" / (name + ".json"))
        c = read(folder / (name + "_shannon.json"))
        ensure(c["model"] == model and exact_lp(c, {}) == value, name)
        if name == "packing":
            ensure(
                model
                == dict(
                    vars="ABZXY",
                    out="ABXY",
                    caps=[["AZX", 4], ["BZY", 4], ["AX", 3], ["BY", 3], ["Z", 2]],
                    fds=[["AZ", "X"], ["BZ", "Y"]],
                )
            )
            charges = lambda s: (
                2 * len(set("AB") & set(s))
                + int(bool(set("ZX") & set(s)))
                + int(bool(set("ZY") & set(s)))
            )
            ensure(all(charges(s) <= b for s, b in model["caps"]))
            ensure(all(charges(u + v) == charges(u) for u, v in model["fds"]))
            continue
        to_paper = lambda e, name=name: (
            e.translate(str.maketrans("ST", "AB")) if name == "seven" else e
        )
        ensure({to_paper(e): b for e, b in model["caps"]} == limits(name, F(1)))
        ensure(set(to_paper(model["out"])) == set(to_paper(model["vars"])) - set("HK"))
        ensure(model["fds"] == [["HK", "XY"], ["HX", "P"], ["HY", "P"], ["KXY", "P"]])
        src = {"five": [], "seven": [2, 1], "eight": [2, 1, 1]}[name]
        validate_profile(name, W, src, F(1), value)
    packed = read(folder / "packed.json")
    ensure(check_dual(packed)["value"] == "6" and packed["model"] == model)


def printed_witness():
    tex = (PAPER / "gap.tex").read_text()
    arr = tex.split(r"\label{eq:rank}")[1].split(r"\end{array}")[0]
    numbers = [
        int(x) for line in arr.splitlines() if "&" in line for x in line.rstrip("\\").split("&")[1:]
    ]
    ensure(tuple(numbers) == W)
    shannon(list(map(F, W)))
    txt = tex.split(r"\label{tab:cmi}")[1].split(r"\end{tabular}")[0]
    table = {}
    for line in txt.splitlines():
        if line.startswith("$"):
            nm, *values = line.rstrip("\\").split("&")
            for pair in nm.split("$")[1].split(","):
                table[pair] = list(map(int, values))
    for i, j in combinations(range(5), 2):
        rem = [1 << t for t in range(5) if t not in (i, j)]

        def cmi(q, rem=rem, i=i, j=j):
            s = sum(x for k, x in enumerate(rem) if q >> k & 1)
            a, b = 1 << i, 1 << j
            return W[s | a] + W[s | b] - W[s] - W[s | a | b]

        ensure([cmi(x) for x in range(8)] == table[SCOPE[i] + SCOPE[j]])
    ensure(len(table) == 10 and all(W[31 ^ (1 << i)] == W[31] for i in range(5)))


def text_terms(c):
    L = []
    for row, v in c["identity"]:
        tp, *args = row
        words = ["".join(ch for i, ch in enumerate(c["vars"]) if s & (1 << i)) for s in args]
        term = ",".join(words[:-1])
        if words[-1]:
            term += r"\mid " + words[-1]
        ensure(tp in ("cmi", "nonneg"))
        term = "[" + term + "]" if tp == "cmi" else "(" + term + ")"
        q = F(v)
        if q.denominator != 1:
            term = r"\frac{" + str(q.numerator) + "}{" + str(q.denominator) + "}" + term
        elif q != 1:
            term = str(q) + term
        L.append("$" + term + "$")
    return L


def copies(folder, printed):
    rows = []
    for m in (2, 3):
        obj = read(folder / ("copies_%d.json" % m))
        ensure(obj["weights"] == {2: [19, 11, 4, 4, 9, 3], 3: [28, 18, 5, 5, 15, 4]}[m])
        ensure(symmetric_form(obj) == {2: F(93, 19), 3: F(137, 28)}[m])
        rows.append(text_terms(obj))

        def cap(d, coeffs=obj["weights"]):
            den, A, X, Y, C, D = coeffs
            return F(A * 2 + X * 4 + Y * 4 + C * 3 + D * (5 - d), den)

        ensure(cap(F(1, m + 1)) == 5 and cap(F(1)) == F(obj["value"]))
    if printed:
        s = "".join(a + " & " + b + r"\\" + "\n" for a, b in zip_longest(*rows, fillvalue=""))
        ensure(s == (PAPER / "copy-terms.tex").read_text(), "printed certificate differs")
    # Local second differences in the affine extension are a finite proof.
    ensure(check_affine() == read(ROOT / "results/hierarchy.json"))
    minima = [[], []]
    for outside in [(a, b, False) for a in range(4) for b in range(a + 1)] + [(0, 0, True)]:
        a, b, known = outside
        L = [local_slacks([twice_local(a, b, s, g, known) for s in range(256)]) for g in [5, 6]]
        for j in [0, 1]:
            v, w = L[0][j], L[1][j]
            minima[j].append((min(v), min(y - x for x, y in zip(v, w, strict=True))))
    for table in minima:
        ensure(tuple(map(min, zip(*table))) == (0, 0))
    # Separately expand the formula without the local-state reduction.
    for m in (2, 3, 4):
        t = 3 * m + 2

        def count(s, m=m):
            bits = [s >> (2 + 3 * i) & 7 for i in range(m)]
            q = sum(x != 0 for x in bits)
            v = sum(x in (2, 3, 6, 7) for x in bits)
            z = bits.count(6)
            w = bits.count(5)
            f = 0
            if (s & 3) != 3 and not set(bits) & {3, 7}:
                if s & 3:
                    f = max(3 - v - 2 * z, 0)
                elif v == 0:
                    f = 2 * (m + 3 - w)
                else:
                    f = 2 * max(3 - v - z, 0)
            return 2 * (m + 3 + 2 * q) - f

        r = [count(s) for s in range(1 << t)]
        shannon(r)
        ensure(r[-1] - r[3] == 4 * m)
        x = F(1, m + 1)
        for i in range(m):
            marginal = [F(r[(s & 3) | ((s >> 2) << (2 + 3 * i))], 2) for s in range(32)]
            ensure(marginal == [F(a, 2) for a in r[:32]])
            vals = [marginal[s] for s in [4, 9, 10, 3, 24, 19, 16]]
            mix = [x * a + (1 - x) * b for a, b in zip(vals, [2, 3, 3, 2, 4, 4, 2], strict=True)]
            ensure(mix == [2, 4, 4, 3, 5 - x, 5, 2])


def linear_rows():
    table = (
        (PAPER / "linear.tex")
        .read_text()
        .split(r"\label{tab:linear}")[1]
        .split(r"\end{tabular}")[0]
    )
    ranks = []
    for line in table.splitlines():
        if line.startswith("$L_"):
            _, *cells, D = line.rstrip("\\").split("&")
            vectors = [[int(z) for z in col.split(",")] if col != "---" else [] for col in cells]
            r = profile(vectors)
            ensure(len(r) == 32 and r[31] == int(D) == r[28] and respects(r, FD5))
            ensure(5 * r[28] == 3 * r[1] + r[6] + r[10] + 2 * r[12] + r[18])
            ranks.append(r)
    ensure(len(ranks) == 6)

    def mix(w):
        ensure(min(w) >= 0)
        return [sum(c * x for c, x in zip(w, col, strict=True)) for col in zip(*ranks, strict=True)]

    for d in [F(0), F(1), F(3, 2)]:
        w = [d / 5, 1 - 3 * d / 5, d / 5, d / 5, F(1), F(0)]
        q = mix(w)
        validate_profile("five", q, [], d, 5 - d / 5)
        ensure([q[i] for i in [1, 6, 10, 12, 18]] == [2, 4, 4, 3, 5 - d])
        z = [
            (1 - d) * a + 5 * d * b / 23
            for a, b in zip([0, 1, 1, 0, 2, 1, 1], [1, 3, 2, 2, 9, 4, 5], strict=True)
        ]
        ensure(min(z) >= 0)
        q = mix([*z[:2], 0, 0, *z[2:4]])
        validate_profile("eight", q, z[4:], d, 9 - 2 * d / 23)
        for scope, bound in list(limits("eight", d).items())[:8]:
            ensure(costs(q, z[4:], scope) == bound, "non-tight cost", scope)
    ensure(F(5, 64) < F(2, 23) < F(1, 5))
    return ranks


def widths():
    V = "ABCHKXYP"
    scopes = limits("eight", F(1))
    bags = [set(e) for e in ("ABCXYP", "ABHXYP", "BHKXYP")]
    ensure(all(any(set(e) <= X for X in bags) for e in scopes))
    ensure((bags[0] & bags[2]) <= bags[1] and bags[0] == set(V) - set("HK"))
    ensure(all(any(set(pair) <= set(e) for e in scopes) for pair in combinations(bags[0], 2)))
    ensure(all(any(set(pair) <= set(e) for e in scopes) for pair in combinations("BHK", 2)))
    g = {"A": 2, "C": 1, "KX": 2, "BHK": 1, "HKP": 1}
    dual = {"ABH": 1, "BKX": 1, "AXY": 1, "CAP": 2, "CBXY": 2}
    legal = 0
    for word in range(1, 1 << len(V)):
        B = {x for i, x in enumerate(V) if (word >> i) & 1}
        ok = all(
            not B & set(head) or B & set(det)
            for det, head in [("HK", "XY"), ("HX", "P"), ("HY", "P"), ("KXY", "P")]
        )
        if any(B == set(S) for S in g):
            ensure(ok)
        if ok and B & bags[0]:
            legal += 1
            ensure(sum(v for e, v in dual.items() if B & set(e)) >= 4)
    ensure(legal == 164)
    for e, b in scopes.items():
        ensure(sum(F(5 * v, 4) for S, v in g.items() if set(S) & set(e)) <= b)
        ensure(F(5, 2) * len(set(e) & set("ABC")) <= b)
    ensure(sum(dual.values()) == sum(g.values()) == 7)
    ensure(F(15, 2) < F(25, 3) < F(35, 4) < 9 - F(2, 23))


def identities(ranks):
    # Contraction slack identity and cost certificates: check a linear form
    # on its coordinate basis, including the constant term.
    for v in range(4):
        q, s, t, f = [F(i == v) for i in range(4)]
        D = f - s - t
        E = 10 * q - s - f
        Z = 15 * q + s - t - 2 * f
        ensure(5 * (8 * q - f) == (5 * q - D) + 2 * E + Z)
        ensure(D + t - 6 * q == E - 2 * (8 * q - f))
        a = 5 * q - s - t
        b = 10 * q - 2 * t
        c = 5 * q - s
        d = 5 * q - t
        ensure(11 * a + 4 * b + 9 * c + 3 * d - 19 * D == 155 * q - 19 * f - s - 3 * t)
        ensure(18 * a + 5 * b + 15 * c + 4 * d - 28 * D == 235 * q - 28 * f - 5 * s - 4 * t)
        ensure(
            155 * q - 19 * f - s - 3 * t + 2 * (235 * q - 28 * f - 5 * s - 4 * t) + 11 * (5 * q - D)
            == 680 * q - 86 * f
        )
    ensure((10 + F(680, 86)) / 2 == F(385, 43))
    # Mixture is affine in (1, delta*a, delta*L, delta*eps, delta).
    # The grid row below uses its upper costs, not an assumed finite law.
    for i in range(5):
        unit, A, L, e, d = [F(j == i) for j in range(5)]
        weights = [unit - A / 2, unit - L + A - e]
        grid = [A, L + A / 2, L + A / 2, L + e, L + A - d, A, L + A]
        which = [1, 6, 10, 12, 18, 16, 28]
        combined = [
            b + sum(w * r[idx] for w, r in zip(weights, [ranks[1], ranks[4]]))
            for b, idx in zip(grid, which)
        ]
        ensure(
            combined
            == [
                2 * unit,
                4 * unit - e,
                4 * unit - e,
                3 * unit,
                5 * unit - d - e,
                2 * unit,
                5 * unit - e,
            ]
        )
    # These polynomials have degree at most two, so three distinct
    # evaluations verify the coefficient identities.
    for x in map(F, [0, 1, 2]):
        ensure(49 * (x - 3) - 4 * x * x == (7 - x) * (4 * x - 21))
        ensure(5 * x * x / 2 - 2 * x - 5 * x * (x - 1) / 2 == x / 2)
    ensure(F(5, 1) / (F(5, 2) * 121) / 2 == F(1, 121))
    grid_report = json.loads(
        json.dumps(dict(integer_certificate=verify_grid(), finite_check=trial()))
    )
    ensure(grid_report == read(ROOT / "results/grid.json"))
    ensure(run_eight() == read(ROOT / "results/plan8.json"))


def rejects(fn, c):
    try:
        fn(c)
    except (ValueError, ArithmeticError, KeyError):
        return
    raise ValueError("damaged certificate accepted")


def negative_tests(folder):
    for name in ["packing", "five", "seven", "eight"]:
        c = read(folder / (name + "_shannon.json"))
        verify = lambda a: exact_lp(a, {})
        for key in ["primal", "dual", "missing"]:
            bad = deepcopy(c)
            if key == "primal":
                bad[key][1] = "1000"
            if key == "dual":
                bad[key][0][1] = "-1"
            if key == "missing":
                bad["dual"].pop()
            rejects(verify, bad)
    for m in [2, 3]:
        c = read(folder / ("copies_%d.json" % m))
        for key in ["primal", "identity"]:
            bad = deepcopy(c)
            if key == "primal":
                bad[key][-1] = "0"
            else:
                bad[key].pop()
            rejects(symmetric_form, bad)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--certificates", type=Path)
    args = p.parse_args()
    folder = args.certificates or ROOT / "certificates"
    check_models(folder)
    printed_witness()
    print(
        "PASS LP primal and dual witnesses for the four models, example dual, printed rank and CMI tables"
    )
    print("PASS four-variable cones", small_four())
    print("PASS ordered tuple substitutions", four_cuts())
    copies(folder, not args.certificates)
    print("PASS conditional copies, affine local slacks and full expansions for 2 to 4 triples")
    ranks = linear_rows()
    widths()
    identities(ranks)
    print("PASS grid and budget algebra, six linear ranks, coverage and bags, Q8 evaluation")
    negative_tests(folder)
    print("PASS 16 corruptions of the bundled LP and copy proofs rejected")
