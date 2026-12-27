"""Evaluate certified exponent intervals from the paper using rational arithmetic.

delta is a rational in [0,1]. An upper bound uses no solver and is safe at
every scale in the paper's normalization. A lower bound is asymptotic.
"""

import argparse
from fractions import Fraction as F
import json
from math import isqrt
from small_exact import ensure


def frontier(delta):
    d = F(delta)
    ensure(0 <= d <= 1, "delta must belong to [0,1]")
    m = max(2, int(1 / d)) if d else None
    thresholds = {
        "first_improving_level": m,
        "P2_Q5": str(min(F(5), (96 - 3 * d) / 19)),
        "P3_Q5": str(min(F(5), (141 - 4 * d) / 28)),
    }
    if m:
        ensure((m + 1) * d > 1 and (m == 2 or m * d <= 1))
    x = F(1, 4096)

    # Interpolate the proven gain at x with the linear construction at 3/2.
    def achievable(top, slope):
        if d <= x:
            # sqrt(d) rounded up in units of 2^-40 using integer comparisons
            y = 2**40
            a = isqrt((d.numerator * y * y) // d.denominator)
            if F(a * a, y * y) < d:
                a += 1
            ensure(F(a * a, y * y) >= d)
            return top - 5 * d * F(a, y)
        w = (F(3, 2) - d) / (F(3, 2) - x)
        return top - slope * d + w * x * (slope - F(5, 64))

    def safe(top):
        if not d:
            return F(top)
        n = int((6 if top == 5 else 10) / d) + 1
        # Evaluate neighboring choices as well as the rounded-up proof level.
        if top == 5:
            return min(
                F(5),
                F(thresholds["P2_Q5"]),
                F(thresholds["P3_Q5"]),
                *(5 - (k * d - 3) / (2 * k * k) for k in (n - 1, n)),
            )
        return min(
            F(9),
            (10 + (691 - 11 * d) / 86) / 2,
            *(9 - (k * d - 5) / (4 * k + 5 * k * (k - 1)) for k in (n - 1, n)),
        )

    ans = {"delta": str(d), "log_base": "N", "copy_relaxation": thresholds}
    for top, slope, scope in [(5, F(1, 5), "KP"), (9, F(2, 23), "BKP")]:
        lin = top - d * slope
        lower = achievable(top, slope)
        upper = safe(top)
        ensure(lin <= lower <= upper <= top)
        if d:
            ensure(lin < lower <= upper < top)
            ensure(top - upper >= (F(2, 49) if top == 5 else F(1, 121)) * d * d)
        ans["Q5" if top == 5 else "Q8"] = {
            "varying_table": scope,
            "budget": str((5 if top == 5 else 6) - d),
            "linear": str(lin),
            "asymptotic_lower": str(lower),
            "finite_size_exponent_upper": str(upper),
            "Shannon": str(top),
        }
    return ans


def tests():
    samples = {F(j, k) for k in range(1, 65) for j in range(k + 1)}
    samples.update(F(1, 2**j) for j in range(7, 81))
    for d in samples:
        frontier(d)
    ensure(frontier(1)["Q8"]["finite_size_exponent_upper"] == "385/43")
    ensure(frontier(1)["Q5"]["finite_size_exponent_upper"] == "137/28")
    print("PASS", len(samples), "rational budget tests (finite regression only)")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("delta", type=F, nargs="?", default=F(1))
    cli.add_argument("--test", action="store_true")
    args = cli.parse_args()
    if args.test:
        tests()
    else:
        print(json.dumps(frontier(args.delta), indent=2))
