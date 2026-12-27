"""Fixed synthetic workload. No Python dependencies outside the standard library."""

import sqlite3
from itertools import product


def check(ok, *detail):
    if not ok:
        raise ValueError(detail)


def cases():
    return list(product(range(3, 8), ("cycle", "path"), (2, 4), ("L", "H", "M")))


def label(case):
    k, shape, q, configuration = case
    return f"{shape[0]}{k}-{q}-{configuration}"


def names(k):
    return "z" + "abcdefg"[:k]


def scopes(k, shape):
    v = names(k)
    return [v[i : i + 2] for i in range(int(shape == "path"), k)] + ["z" + v[2:]]


def cq(case, counts):
    k, shape, _, _ = case
    v = names(k)
    edges = scopes(k, shape)
    return dict(
        vars=v,
        out=v[1:],
        fds=[[edges[-1][:-1], v[-1]]],
        caps=[[s, (n - 1).bit_length()] for s, n in zip(edges, counts, strict=True)],
    )


def expected(case):
    k, shape, q, which = case
    sizes = []
    full = answers = 0
    for code in "LH" if which == "M" else which:
        if code == "L":
            mult = int(shape == "path" and k % 2)
            f = a = q ** (k + mult)
            guard = q ** (k - 1)
        else:
            f = q ** (k + k % 2)
            a = q ** (k - k % 2)
            guard = f
        sizes.append(guard)
        full += f
        answers += a
    counts = [q * q * len(sizes)] * (k - int(shape == "path")) + [sum(sizes)]
    return dict(counts=counts, full=full, answers=answers)


def witnesses(case):
    k, shape, q, which = case
    if which in ("L", "M"):
        if shape == "path" and k % 2:
            for vals in product(*(range(q * q if i % 2 else 1) for i in range(1, k + 1))):
                yield (vals[-1], *vals)
        else:
            for vals in product(range(q), repeat=k):
                yield (*vals, (vals[0] + sum(vals[2:])) % q)
    if which in ("H", "M"):
        # Each column uses disjoint low/high values even when the column is constant.
        for vec in product(range(q * q), repeat=1 + (k - 1) // 2):
            z = vec[0]
            xs = [vec[i // 2] if not i % 2 else 0 for i in range(1, k)]
            yield tuple(q * q + a for a in (z, *xs, 0 if k % 2 else z))


def materialize(case):
    k, shape, q, which = case
    v = names(k)
    edges = scopes(k, shape)
    indices = [[v.index(x) for x in s] for s in edges]
    tables = [set() for s in edges]
    generated = 0
    for row in witnesses(case):
        generated += 1
        for tab, ix in zip(tables, indices, strict=True):
            tab.add(tuple(row[i] for i in ix))
    counts = list(map(len, tables))
    check(len({r[:-1] for r in tables[-1]}) == counts[-1], case, "FD")
    db = sqlite3.connect(":memory:")
    try:
        db.execute("PRAGMA temp_store=MEMORY")
        for i, (s, tab) in enumerate(zip(edges, tables, strict=True)):
            cols = ",".join(s)
            db.execute(f"CREATE TABLE r{i} ({cols},PRIMARY KEY ({cols})) WITHOUT ROWID")
            db.executemany(f"INSERT INTO r{i} VALUES ({','.join('?' * len(s))})", sorted(tab))
        # Start with the guard, probe x2 -> x1, then test the remaining relations.
        i = edges.index(v[1:3])
        db.execute(f"CREATE INDEX by_x2 ON r{i} ({v[2]},{v[1]})")
        seq = [len(edges) - 1, i] + [j for j in range(len(edges) - 1) if j != i]
        plan = " NATURAL JOIN ".join(f"r{j}" for j in seq)
        full = db.execute(f"SELECT count(*) FROM {plan}").fetchone()[0]
        sql = f"SELECT DISTINCT {','.join(v[1:])} FROM {plan}"
        answers = db.execute(f"SELECT count(*) FROM ({sql})").fetchone()[0]
    finally:
        db.close()
    got = dict(counts=counts, full=full, answers=answers)
    check(got == expected(case) and generated == full, case, got, expected(case), generated)
    return got
