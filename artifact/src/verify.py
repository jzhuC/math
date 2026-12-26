"""Independent, exact certificate checker. Python 3.10+ standard library only.
It never imports the LP row generator or a numerical package, and does not
use assert (so -O does not disable any check)."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import lcm

from small_exact import ensure


def units(m):
    return [1 << i for i in range(m.bit_length()) if m & (1 << i)]


def msk(names, w):
    ensure(set(w) <= set(names) and len(set(w)) == len(w), "bad word", w)
    return sum(1 << names.index(x) for x in w)


def linear(*terms):
    a = defaultdict(F)
    for value, s in terms:
        if s:
            a[s] += value
    return {s: x for s, x in a.items() if x}


def cmi(x, y, z=0):
    return linear((1, x | z), (1, y | z), (-1, z), (-1, x | y | z))


def scale(w, d):
    return {s: w * v for s, v in d.items() if w * v}


def info(vec, x, y, a, b):
    ensure(len(vec) == 9)
    forms = [
        cmi(x, y),
        cmi(x, y, a),
        cmi(x, a, y),
        cmi(y, a, x),
        cmi(x, y, b),
        cmi(x, b, y),
        cmi(y, b, x),
        cmi(a, b),
        cmi(a, b, x),
    ]
    return linear(
        *(
            (v * w * (1 if i == 0 else -1), s)
            for i, (w, d) in enumerate(zip(vec, forms))
            for s, v in d.items()
        )
    )


def read(path):
    return json.loads(path.read_text())


def shannon(p):
    """Return an integer multiple of p after checking all elemental inequalities."""
    ensure(p[0] == 0 and len(p).bit_count() == 1, "wrong primal shape")
    den = lcm(*(a.denominator for a in p))
    a = [int(x * den) for x in p]
    t = len(p) - 1
    for v in units(t):
        ensure(a[t] >= a[t ^ v], "monotonicity", v)
    for x, y in combinations(units(t), 2):
        rest = t ^ x ^ y
        s = rest
        while True:
            ensure(a[s | x] + a[s | y] >= a[s] + a[s | x | y], "submodularity", x, y, s)
            if not s:
                break
            s = (s - 1) & rest
    return a


def model_rows(m, is_lemma=False):
    names = m["vars"]
    ensure(len(names) == len(set(names)))
    mask = lambda s: msk(names, s)
    if not is_lemma:
        ensure(set(names) == set("".join(s for s, _ in m["caps"])))
    rows = {}

    def guard(l, y):
        ensure(
            not set(l) & set(y) and any(set(l + y) <= set(e) for e, _ in m["caps"]),
            "uncovered dependency",
            l,
            y,
        )
        if l and y and not m.get("cyclic", False):
            ensure(max(map(names.index, l)) < min(map(names.index, y)), "topological order", l, y)

    for i, (s, b) in enumerate(m["caps"]):
        ensure(F(b) >= 0)
        rows["cap", i] = linear((1, mask(s))), F(b)
    for i, (l, y) in enumerate(m["fds"]):
        guard(l, y)
        rows["fd", i] = linear((1, mask(l + y)), (-1, mask(l))), 0
    for i, (l, y, c, b) in enumerate(m.get("norm", [])):
        guard(l, y)
        ensure(F(c) >= 0 and F(b) >= 0)
        rows["norm", i] = linear((1, mask(l + y)), (F(c) - 1, mask(l))), F(b)
    return rows


def add_copy_rows(n, steps, rows):
    for j, (src, given) in enumerate(steps):
        prior = (1 << n) - 1
        ensure(src and all(0 < s <= prior for s in src) and 0 <= given <= prior)
        group = ((1 << len(src)) - 1) << n
        for u0 in range(1, 1 << len(src)):
            u = u0 << n
            old = 0
            for i, x in enumerate(src):
                if (u0 >> i) & 1:
                    old |= x
            for w in range(prior + 1):
                if (w | given) != given:
                    continue
                for sign in (-1, 1):
                    rows["match", j, u, w, sign] = linear((sign, w | u), (-sign, w | old)), 0
        rows["copy", j] = cmi(group, prior ^ given, given), 0
        n += len(src)
    return n


def exact_lp(c, lemmas):
    m = c["model"]
    names = m["vars"]
    islemma = "lemma" in c
    rows = model_rows(m, islemma)
    n = add_copy_rows(len(names), c.get("copies", []), rows)
    t = 2**n - 1
    for extra in c.get("extra", []):
        typ, key, *args = extra
        ensure(typ == "form" and key in lemmas)
        ensure(len(args) == 4 and all(0 <= s <= t for s in args))
        rows[tuple(extra)] = info(lemmas[key], *args), 0
    if islemma:
        ensure(
            names == "XYAB"
            and not m["caps"]
            and not m["fds"]
            and not m.get("norm")
            and not c.get("extra")
        )
        obj = info(c["coefficients"], 1, 2, 4, 8)
        ensure(obj == {int(k): v for k, v in c["objective"].items()})
        ensure(F(c["value"]) == 0)
    else:
        ensure("objective" not in c)
        obj = linear((1, msk(names, m["out"])))
    p = list(map(F, c["primal"]))
    ensure(len(p) == t + 1)
    shannon(p)
    dot = lambda a: sum(p[i] * v for i, v in a.items())
    v = F(c["value"])
    ensure(dot(obj) == v, "objective disagreement", dot(obj), v)
    for tag, (a, b) in rows.items():
        ensure(dot(a) <= b, "infeasible", tag, dot(a), b)
    acc = defaultdict(F)
    bound = F(0)
    for tag, coef in c["dual"]:
        typ, *args = tag
        w = F(coef)
        ensure(w > 0, "dual coefficient")
        if typ == "mono":
            (x,) = args
            ensure(x in units(t))
            a, b = linear((1, t ^ x), (-1, t)), 0
        elif typ == "cmi":
            x, y, k = args
            ensure(x in units(t) and y in units(t) and x != y and 0 <= k <= t and not k & (x | y))
            a, b = scale(-1, cmi(x, y, k)), 0
        else:
            a, b = rows[tuple(tag)]
        for s, h in a.items():
            acc[s] += w * h
        bound += w * b
    ensure({s: h for s, h in acc.items() if h} == obj, "Farkas identity")
    ensure(bound == v, "dual bound", bound, v)
    return v


def symmetric_form(c):
    t = c["t"]
    names = "XYHKPhkpuvq"[: 2 + 3 * t]
    ensure(c["vars"] == names and t in (2, 3))
    p = list(map(F, c["primal"]))
    ensure(len(p) == 1 << len(names))
    a = shannon(p)
    # The primal lives on all subsets, not just the quotient.
    groups = [(4 << j, 8 << j, 16 << j) for j in range(0, 3 * t, 3)]
    full = len(a) - 1
    ensure(p[full] == sum(p[3 | h | k | u] for h, k, u in groups) - (t - 1) * p[3])
    for h, k, u in groups:
        ensure(p[3 | h | k | u] <= 5, "per-triple guard bounds")
        ensure(p[h] <= 2 and p[k | 1] <= 4 and p[k | 2] <= 4 and p[3] <= 3 and p[k | u] <= 4)
        for z, r in [(h | k, 3), (h | 1, u), (h | 2, u), (k | 3, u)]:
            ensure(a[z | r] == a[z])

    # Compute each orbit by closing the FDs and explicitly sorting labels.
    def orbit(s):
        changed = True
        while changed:
            old = s
            for h, k, u in groups:
                if s & h and s & k:
                    s |= 3
                if (s & h and s & 3) or (s & k and (s & 3) == 3):
                    s |= u
            changed = old != s
        parts = tuple(
            sorted(
                "".join(z for z, i in zip("HKP", g) if i & s)
                for g in groups
                if any(s & i for i in g)
            )
        )
        return (s & 3).bit_count(), parts

    values = {}
    coords = []
    for s, r in enumerate(a):
        u = orbit(s)
        ensure(values.setdefault(u, r) == r, "orbit inconsistency", s)
        coords.append(u)

    # Under conditioning on XY the triples are independent, so all
    # mixed entropies containing XY expand into one-copy terms.
    def expand(s):
        q, parts = coords[s]
        if q != 2:
            return {(q, parts): 1} if s else {}
        d = defaultdict(int)
        d[(2, ())] = 1 - len(parts)
        for part in parts:
            d[(2, (part,))] += 1
        ensure(a[s] == sum(values[k] * v for k, v in d.items()))
        return d

    E = [expand(s) for s in range(len(a))]
    acc = defaultdict(F)

    def add(c, s):
        for k, v in E[s].items():
            acc[k] += c * v

    # Add the positive slacks; subtract the claimed inequality.
    for tag, v in c["identity"]:
        w = F(v)
        ensure(w > 0)
        tp, *masks = tag
        union = 0
        for s in masks:
            ensure(0 <= s <= full and not s & union, "invalid grouped term")
            union |= s
        if tp == "cmi":
            x, y, z = masks
            add(w, x | z)
            add(w, y | z)
            add(-w, z)
            add(-w, union)
        else:
            ensure(tp == "nonneg")
            x, z = masks
            add(w, union)
            add(-w, z)
    z, *coef = c["weights"]
    ensure(z > 0 and len(coef) == 5 and coef[1] == coef[2] and min(coef) >= 0)
    for w, s in zip(coef, [4, 9, 10, 3, 24]):
        add(-w, s)
    add(z, 19)
    ensure(not any(acc.values()), "copy identity", dict(acc))
    value = F(sum(w * v for w, v in zip(coef, [2, 4, 4, 3, 4])), z)
    ensure(value == p[19] == F(c["value"]), "symmetric value")
    return value
