"""Compact estimators and finite lower witnesses for ordered statistics, including the SCC extension.
All attributes are single characters and the private-block specialization uses model['vars'] as a topological order.
Within the norm input, c means 1/p (c=0 means max-degree).
"""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import floor

from cones import bits, mask, plus, recover, solve, solve_cq, word


def statistics(m, strict=False):
    names = m["vars"]
    if not set(m["out"]) <= set(names) or len(set(names)) != len(names):
        raise ValueError("attribute names")
    allcaps = m["caps"]
    if set("".join(e for e, b in allcaps)) != set(names):
        raise ValueError("incomplete query")
    # Cardinality on a scope already guards itself.
    for e, b in allcaps:
        if F(b) < 0:
            raise ValueError("negative budget", e)
        yield 0, mask(names, e), F(1), F(b)
    inputs = [(u, y, 0, 0) for u, y in m["fds"]] + m.get("norm", [])
    for u, y, c, b in inputs:
        if set(u) & set(y) or not any(set(u + y) <= set(e) for e, _ in allcaps):
            raise ValueError("disjointness or guard", u, y)
        U, Y = mask(names, u), mask(names, y)
        if strict and U and Y and U.bit_length() > (Y & -Y).bit_length() - 1:
            raise ValueError("not topological", u, y)
        if F(b) < 0 or F(c) < 0:
            raise ValueError("negative budget or inverse p")
        yield U, Y, F(c), F(b)


def fd_blocks(m):
    """Unique minimal forced support for each independent output layer.
    A None entry means the corresponding increment vanishes identically.
    """
    if m.get("norm"):
        raise ValueError("FD specialization")
    names = m["vars"]
    hidden = ((1 << len(names)) - 1) ^ mask(names, m["out"])
    list(statistics(m, strict=True))
    parents = defaultdict(list)
    for left, right in m["fds"]:
        u = mask(names, left) & hidden
        if u.bit_count() > 1:
            raise ValueError("more than one hidden determinant")
        for j in bits(mask(names, right)):
            parents[j].append(u)
    forced = {}
    for i in bits((1 << len(names)) - 1):
        support = i
        for z in parents[i]:
            if not z or not forced[z]:
                support = 0
                break
            support |= forced[z]
        forced[i] = support
    return {i: (forced[i] or None) for i in bits(mask(names, m["out"]))}


def fd_lp(m):
    B = [s for s in fd_blocks(m).values() if s]
    rows = []
    for j, (e, b) in enumerate(m["caps"]):
        E = mask(m["vars"], e)
        rows.append((("cap", j), {i + 1: 1 for i, s in enumerate(B) if s & E}, F(b)))
    rows.extend((("nonneg", i), {i: -1}, 0) for i in range(1, len(B) + 1))
    return B, rows, {i + 1: 1 for i in range(len(B))}


def compact_fd(m):
    B, rows, obj = fd_lp(m)
    if not B:
        return F(0), {}, {}
    sol = solve(len(B), rows, obj)
    v, weights, d = recover(len(B), rows, obj, sol)
    return (
        v,
        {s: w for s, w in zip(B, weights) if w},
        {i: w for i, w in enumerate(d[: len(m["caps"])]) if w},
    )


def ordered_stages(m):
    """SCC order from FD and norm-statistic arcs. No external graph library."""
    names = m["vars"]
    full = (1 << len(names)) - 1
    out = mask(names, m["out"])
    stats = list(statistics(m))
    if all(not u or not y or u.bit_length() < (y & -y).bit_length() for u, y, c, b in stats):
        stages = list(bits(full))
    else:
        reach = {v: v for v in bits(full)}
        for u, y, c, b in stats:
            for v in bits(u):
                reach[v] |= y
        for k in bits(full):
            for v in bits(full):
                if reach[v] & k:
                    reach[v] |= reach[k]
        stages = []
        remaining = full
        while remaining:
            # a vertex in a source SCC has no non-mutual predecessor
            x = next(
                v
                for v in bits(remaining)
                if all(not (reach[w] & v) or (reach[v] & w) for w in bits(remaining))
            )
            component = sum(w for w in bits(remaining) if reach[w] & x)
            stages.append(component)
            remaining ^= component
    rank = {z: i for i, s in enumerate(stages) for z in bits(s)}
    for u, y, c, b in stats:
        if not y:
            continue
        first = min(rank[z] for z in bits(y))
        if any(rank[z] > first for z in bits(u)):
            raise ArithmeticError("stage order")
        if (u & ((full ^ out) | stages[first])).bit_count() > 1:
            raise ValueError(
                "two or more unresolved conditioning variables", word(names, u), word(names, y)
            )
    return stages, rank


def norm_lp(m):
    """An output layer can be shared with hidden variables in all stages
    through its own and later visible variables in that same stage.
    """
    names = m["vars"]
    output = mask(names, m["out"])
    stages, rank = ordered_stages(m)
    rows = []
    ids = {}
    obj = {}
    avail = {}

    def col(*a):
        return ids.setdefault(a, len(ids) + 1)

    seen = 0
    visible = 0
    for group in stages:
        seen |= group
        for i in bits(group & output):
            visible |= i
            avail[i] = seen & ~visible
            r = col("r", i)
            obj[r] = 1
            rows.append((("nn", i), {r: -1}, 0))
            for z in bits(avail[i]):
                w = col("w", i, z)
                rows.extend([(("nn", i, z), {w: -1}, 0), (("le", i, z), {w: 1, r: -1}, 0)])
    for j, (u, y, c, b) in enumerate(statistics(m)):
        charge = {}
        first = min((rank[z] for z in bits(y)), default=len(stages))
        for i in avail:
            r = col("r", i)
            if u & i:
                charge = plus((1, charge), (c, {r: 1}))
                continue
            targets = (u | y) & avail[i]
            if y & i:
                whole = r
            elif not targets:
                continue
            elif targets.bit_count() == 1:
                whole = col("w", i, targets)
            else:
                whole = col("t", i, j)
                for z in bits(targets):
                    rows.append((("max", i, j, z), {col("w", i, z): 1, whole: -1}, 0))
            if rank[i] < first:
                charge = plus((1, charge), (c, {whole: 1}))
            else:
                charge = plus((1, charge), (1, {whole: 1}))
                uz = u & avail[i]
                if uz:
                    if uz.bit_count() > 1:
                        raise ArithmeticError("multiple unknowns at eligible layer")
                    charge = plus((1, charge), (c - 1, {col("w", i, uz): 1}))
        rows.append((("stat", j), charge, b))
    return ids, rows, obj


def compact_norm(m):
    ids, rows, obj = norm_lp(m)
    if not ids:
        return F(0), {}
    sol = solve(len(ids), rows, obj)
    v, w, d = recover(len(ids), rows, obj, sol)
    blocks = defaultdict(F)
    for j in bits(mask(m["vars"], m["out"])):
        r = w[ids["r", j] - 1]
        endpoints = {tag[2]: w[k - 1] for tag, k in ids.items() if tag[:2] == ("w", j)}
        prev = F(0)
        for b in sorted({*endpoints.values(), r}):
            if b > prev:
                blocks[j | sum(z for z, x in endpoints.items() if x >= b)] += b - prev
                prev = b
    check_blocks(m, v, blocks)
    return v, dict(blocks)


def check_blocks(m, v, blocks):
    def h(e):
        return sum((x for s, x in blocks.items() if s & e), F(0))

    if any(x < 0 for x in blocks.values()) or h(mask(m["vars"], m["out"])) != v:
        raise ArithmeticError("objective")
    for l, y, c, b in statistics(m):
        if c * h(l) + h(l | y) - h(l) > b:
            raise ArithmeticError(l, y, c, b)


def projections(m, blocks, scale=1, base=2, limit=200000):
    """Materialize the support projections of a finite block construction.
    For rational w use base^floor(scale*w); the method extends to arbitrary logs.
    """
    factors = [(s, base ** floor(F(scale) * w)) for s, w in blocks.items()]
    count = 1
    for _, c in factors:
        count *= c
    if count > limit:
        raise ValueError("explicit test exceeds limit", count)

    def keys(e):
        return [i for i, z in enumerate(m["vars"]) if z in e]

    atoms = [keys(e) for e, b in m["caps"]]
    answer = keys(m["out"])
    data = [set() for _ in atoms]
    rows = set()
    for t in product(*(range(c) for s, c in factors)):
        record = [
            tuple(t[j] for j, (s, _) in enumerate(factors) if s & (1 << i))
            for i in range(len(m["vars"]))
        ]
        rows.add(tuple(record[i] for i in answer))
        for E, R in zip(atoms, data):
            R.add(tuple(record[i] for i in E))
    for (edge, b), R in zip(m["caps"], data):
        power = F(b) * scale
        if len(R) ** power.denominator > base**power.numerator:
            raise ArithmeticError("atom cap")
        for l, y in m["fds"]:
            if not set(l + y) <= set(edge):
                continue
            d = {}
            for t in R:
                key = tuple(t[edge.index(x)] for x in l)
                val = tuple(t[edge.index(x)] for x in y)
                if d.setdefault(key, val) != val:
                    raise ArithmeticError("FD violation")
        for u, y, c, b in m.get("norm", []):
            if not set(u + y) <= set(edge):
                continue
            counts = defaultdict(set)
            for t in R:
                counts[tuple(t[edge.index(x)] for x in u)].add(tuple(t[edge.index(x)] for x in y))
            ds = list(map(len, counts.values()))
            if len(set(ds)) != 1:
                raise ArithmeticError("nonconstant degrees")
            inv = F(c)
            # raise the entire relation to an integer power for an exact comparison
            den = inv.denominator * F(b).denominator
            if len(ds) ** int(inv * den) * ds[0] ** den > base ** int(F(b) * scale * den):
                raise ArithmeticError("norm cap")
    if len(rows) != count:
        raise ArithmeticError("visible block coverage")
    return rows, data


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("model", help="JSON instance or JSON certificate with model key")
    cli.add_argument("--check-full", action="store_true")
    cli.add_argument("--materialize", type=int)
    args = cli.parse_args()
    with open(args.model) as f:
        m = json.load(f)
    m = m.get("model", m)
    v, blocks = compact_norm(m)
    print("log bound", v, "block weights", {word(m["vars"], s): str(w) for s, w in blocks.items()})
    if not m.get("norm") and all(
        (not l or max(map(m["vars"].index, l)) < min(map(m["vars"].index, y)))
        for l, y in m["fds"]
        if y
    ):
        vf, bb, d = compact_fd(m)
        check_blocks(m, vf, bb)
        if v != vf:
            raise ArithmeticError("specialization disagrees")
        print("FD packing dual (0-based)", {j: str(t) for j, t in d.items()})
    if args.check_full:
        print("full Shannon LP (float)", solve_cq(m)[0][0])
    if args.materialize:
        a, t = projections(m, blocks, args.materialize)
        print("distinct witnessed answers", len(a), "atom sizes", list(map(len, t)))
