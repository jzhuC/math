"""A compact, directly checkable Shannon identity for an FD packing.
No entropy LP is constructed. Verification uses only the standard library.
A term H(Y|X) is denoted ['H',Y,X]. A term I(A;B|X) is ['I',A,B,X].
Masks use model order, with the first symbol at the low bit.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import lcm

from small_exact import ensure


def bits(s):
    while s:
        x = s & -s
        yield x
        s ^= x


def mask(m, word):
    ensure(set(word) <= set(m["vars"]))
    return sum(1 << m["vars"].index(c) for c in set(word))


def produce(m):
    from compact import compact_fd, fd_blocks

    names = m["vars"]
    out = mask(m, m["out"])
    hidden = ((1 << len(names)) - 1) ^ out
    value, primal, dual = compact_fd(m)
    supports = fd_blocks(m)
    byhead = defaultdict(list)
    for j, (u, vs) in enumerate(m["fds"]):
        for v in bits(mask(m, vs)):
            byhead[v].append((mask(m, u), j))

    # A shortest reverse path to an edge or to a rule with all-visible inputs.
    def path(i, E):
        queue = [i]
        prev = {i: []}
        for v in queue:
            if E & v:
                return prev[v]
            for u, j in byhead[v]:
                w = u & hidden
                if not w:
                    return prev[v] + [(v, u, w, j)]
                if w not in prev:
                    prev[w] = prev[v] + [(v, u, w, j)]
                    queue.append(w)
        raise ArithmeticError("no backwards path", i, E)

    pieces = defaultdict(F)
    fd = defaultdict(F)

    def addH(w, y, x):
        if w and y & ~x:
            pieces["H", y & ~x, x] += w

    def addI(w, y, z, x):
        y &= ~x
        z &= ~x
        if not w or not y or not z:
            return
        if y & z:
            addH(w, y & z, x)
            addI(w, y, z, x | (y & z))
        else:
            pieces["I", y, z, x] += w

    def reverse(i, E, weight):
        A = out & (i - 1)
        context = A | E
        for v, u, w, j in path(i, E):
            ensure((u & ~(context | w)) == 0)
            fd[j, v] += weight
            addH(weight, w, context | v)
            addI(weight, v, (context | w) & ~u, u)

    assigned = defaultdict(F)
    for i, S in supports.items():
        if S is None:
            reverse(i, 0, F(1))
            continue
        left = F(1)
        for j, w in sorted(dual.items()):
            e = mask(m, m["caps"][j][0])
            if left and e & S:
                use = min(left, w)
                assigned[i, j] = use
                left -= use
                reverse(i, e, use)
        ensure(not left, "uncovered output")
    for j, w in dual.items():
        e = mask(m, m["caps"][j][0])
        addH(w, e, out)
        for i in bits(out):
            addI(w - assigned[i, j], i, e, out & (i - 1))
    wts = [*pieces.values(), *fd.values(), *dual.values()]
    cert = dict(
        model=m,
        value=str(value),
        blocks=[[s, str(w)] for s, w in primal.items()],
        atoms=[[j, str(w)] for j, w in dual.items()],
        dependencies=[[j, v, str(w)] for (j, v), w in fd.items()],
        slacks=[[list(tag), str(w)] for tag, w in pieces.items()],
        denominator=lcm(*(v.denominator for v in wts)),
    )
    verify(cert)
    return cert


def verify(c):
    m = c["model"]
    out = mask(m, m["out"])
    t = (1 << len(m["vars"])) - 1
    ensure(not m.get("norm"))
    lhs = defaultdict(F)
    rhs = defaultdict(F)

    def H(v, u, w, target):
        target[v | u] += w
        target[u] -= w

    H(out, 0, -1, lhs)
    cost = F(0)
    scale = c["denominator"]

    def wgt(x):
        w = F(x)
        ensure(w > 0 and (scale * w).denominator == 1)
        return w

    for j, q in c["atoms"]:
        s, b = m["caps"][j]
        w = wgt(q)
        cost += w * F(b)
        H(mask(m, s), 0, w, lhs)
    for j, v, q in c["dependencies"]:
        u, vs = m["fds"][j]
        ensure(v and not v & (v - 1) and v & mask(m, vs))
        H(v, mask(m, u), wgt(q), lhs)
    for tag, q in c["slacks"]:
        w = wgt(q)
        typ, *args = tag
        total = 0
        for x in args:
            ensure(0 <= x <= t and not total & x)
            total |= x
        if typ == "H":
            v, u = args
            H(v, u, w, rhs)
        elif typ == "I":
            a, b, u = args
            H(a, u, w, rhs)
            H(a, u | b, -w, rhs)
        else:
            raise ArithmeticError("unknown term")
    ensure(all(lhs[z] == rhs[z] for z in set(lhs) | set(rhs)), "failed Shannon identity")
    blocks = c["blocks"]
    ensure(all(1 <= s <= t and F(q) > 0 for s, q in blocks))

    def g(word):
        return sum((F(q) for s, q in blocks if s & mask(m, word)), F(0))

    for u, v in m["fds"]:
        ensure(any(set(u + v) <= set(e) for e, b in m["caps"]))
        ensure(g(u + v) == g(u))
    for e, b in m["caps"]:
        ensure(g(e) <= F(b))
    ensure(cost == F(c["value"]) == g(m["out"]))
    return dict(
        n=len(m["vars"]),
        value=str(cost),
        denominator=scale,
        slacks=len(c["slacks"]),
        used_fd_heads=len(c["dependencies"]),
        used_atoms=len(c["atoms"]),
    )
