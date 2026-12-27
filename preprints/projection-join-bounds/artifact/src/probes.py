"""Validate Q8 duplicate-witness and varying-BKP stress controls.

Counts list elements examined after indexing. The operators use set semantics.
The larger full-join counts are analytic. We run an independent reference
enumeration for the two smallest M and compare all projected answers.
"""

import csv
import io
import sys
from fractions import Fraction as F
from math import isqrt

from small_exact import ROOT, ensure
from plan7 import SCOPES, plans
from plan8 import ordinary, plan8, prefix_db


def make(M, budget):
    inputs = {e: set() for e in (*SCOPES, "CAP", "CBXY")}
    for edge, rows in inputs.items():
        ensure(not ("A" in edge and "K" in edge))
        for i in range(M if "A" in edge or "K" in edge else 1):
            rows.add(tuple(i if x in "AK" else 0 for x in edge))
    inputs["BKP"].update((0, k, 0) for k in range(M, budget))
    return inputs


def test():
    result = []
    for N in (2, 3, 4, 6, 8):
        M = N**5
        for delta in (F(1), F(1, 2), F(0)):
            power = 6 - delta
            budget = N**power.numerator if power.denominator == 1 else isqrt(N**power.numerator)
            R = make(M, budget)
            ensure(
                budget**power.denominator <= N**power.numerator < (budget + 1) ** power.denominator
            )
            ensure(len(R["BKP"]) == budget)
            base, counters = plans(R)
            ans, last = plan8(R)
            ensure(len(base) == len(ans) == last == M)
            ensure(all((i, 0, 0, 0, 0, 0) in ans for i in range(M)))
            ensure(counters["triangle_rows"] == M and counters["intersection_scans"] == 2 * M)
            if N <= 3:
                ensure(ans == ordinary(R) and ans == ordinary(prefix_db(R)))
            result.append([N, str(delta), M, budget, M * M, len(ans), 2 * M, last, N <= 3])
    f = io.StringIO()
    cw = csv.writer(f, lineterminator="\n")
    cw.writerow(
        [
            "N",
            "delta",
            "M",
            "BKP_rows",
            "full_size_by_formula",
            "answers",
            "inner_scans",
            "outer_scans",
            "also_enumerated_full",
        ]
    )
    cw.writerows(result)
    return f.getvalue()


if __name__ == "__main__":
    expected = test()
    if "--csv" in sys.argv:
        print(expected, end="")
    else:
        ensure(expected == (ROOT / "results/probes.csv").read_text())
        print("PASS 15 Q8 probe tests, 6 with full reference enumeration")
