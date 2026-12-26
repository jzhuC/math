"""Exact finite affine certificate for the strict repeated-copy hierarchy.

For m >= 2 the outside summaries reduce to 10 pairs plus one state
where XY is known. All local slack values are affine functions of
gamma = m+3 - (# of outside HP groups). gamma >= 5. The code checks
the value at 5 and the slope using the value at 6.
"""

import json
from itertools import combinations

from small_exact import ensure


def twice_local(nk, nkp, s, gamma, known=False):
    """2*(r(S)-constant) on a local eight-attribute subset.
    Bits X,Y,H1,K1,P1,H2,K2,P2. The subtracted constant is
    2*(nonempty outside groups) + (#outside HP).
    """
    a = (s >> 2) & 7
    b = s >> 5
    residual = gamma + 2 * ((a != 0) + (b != 0))
    if known or a & 3 == 3 or b & 3 == 3 or s & 3 == 3:
        return 2 * residual
    v = nk + int(a & 2 != 0) + int(b & 2 != 0)
    z = nkp + int(a == 6) + int(b == 6)
    w = int(a == 5) + int(b == 5)
    if s & 3:
        return 2 * residual - max(3 - v - 2 * z, 0)
    if v:
        return 2 * (residual - max(3 - v - z, 0))
    return 2 * (residual - gamma + w)


def local_slacks(tab):
    mono = []
    cmi = []
    fd = []
    for s, t in enumerate(tab):
        free = [1 << k for k in range(8) if s & (1 << k) == 0]
        mono.extend(tab[s | z] - t for z in free)
        cmi.extend(tab[s | z] + tab[s | w] - tab[s | z | w] - t for z, w in combinations(free, 2))
        for h, k, p in [(4, 8, 16), (32, 64, 128)]:
            for x, y in [(h | k, 3), (h | 1, p), (h | 2, p), (k | 3, p), (p | 3, h | k)]:
                if s & x == x:
                    fd.append(tab[s | y] - t)
    return mono, cmi, fd


def check():
    totals = [0, 0, 0]
    states = [(u, v, False) for u in range(4) for v in range(u + 1)] + [(0, 0, True)]
    for nk, nkp, known in states:
        l = [local_slacks([twice_local(nk, nkp, s, c, known) for s in range(256)]) for c in (5, 6)]
        for col in range(3):
            a, b = l[0][col], l[1][col]
            totals[col] += len(a)
            ensure(
                min(a) >= 0 and min(y - x for x, y in zip(a, b)) >= 0,
                "affine slack",
                col,
                nk,
                nkp,
                known,
            )
            if col == 2:
                ensure(max(a) == max(b) == 0)
    for c in (5, 6):
        p = [twice_local(0, 0, s, c) for s in range(256)]
        ensure(
            [p[j] for j in (0, 4, 9, 10, 3, 24, 19, 31)]
            == [0, 4, 2 * c + 2, 2 * c + 2, 2 * c, 2 * c + 2, 2 * c + 4, 2 * c + 4]
        )
        for x in range(32):
            for y in range(8):
                ensure(p[x | (y << 5) | 3] == p[x | 3] + p[(y << 2) | 3] - p[3])
    return dict(
        contexts=len(states),
        increments=totals[0],
        cmi=totals[1],
        fds=totals[2],
        parameter="gamma >= 5",
        tests="exact integer intercept and slope",
        levels="every m >= 2",
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
