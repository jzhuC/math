"""Read-only follow-up to Section 9 of the 22 Dec 2026 draft.

Recompute bounds directly from the exact, archived degree moments.  No
LP solver or original data download is used.  Python 3.10+ standard library.
Run 'python3 -S artifact/flight_baseline.py' for a summary or add --csv
to write the instance table to stdout.  Run artifact/src/flight_verify.py --audit
separately to verify the stored LP witnesses.
"""
import csv
import gzip
import json
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from statistics import median

RESULTS = Path(__file__).resolve().parent / "results"
SCALE = 256


def require(test, context):
    if not test:
        raise ValueError(context)


def tick(n, divisor=1):
    """Smallest integer k with 2**(k/256) >= n**(1/divisor)."""
    require(divisor in (1, 2) and n >= 1, (n, divisor))
    p = n ** (SCALE // divisor)
    k = (p - 1).bit_length()
    require((1 << k) >= p and (k == 0 or (1 << (k - 1)) < p), k)
    return k


def direct(st):
    """Return candidate name, rounded log cost in ticks and exact integer upper.

    For U=A, the answer projected onto X,Y,P at a particular A is a subset
    of the Cartesian product of three per-A projections. For U=AZ we count
    all full witnesses, before dropping Z. In both cases use one infinity
    norm and two 2-norms, and minimize over the three choices.
    """
    d = st["moments"]
    out = []
    for u in ("A", "AZ"):
        for x in "XYP":
            sup = d[f"{u}:{x}"][0]
            s, t = (d[f"{u}:{y}"][1] for y in "XYP" if y != x)
            ticks = tick(sup) + tick(s, 2) + tick(t, 2)
            out.append((f"{u} max-{x}", ticks, isqrt(sup * sup * s * t)))
    # A row of AZX has at most one possible Y,P pair if both FDs hold.
    if {"AZ:Y", "AZ:P"}.issubset(st["fds"]):
        require(d["AZ:Y"][0] == d["AZ:P"][0] == 1, "FD")
        n = st["ndvs"]["AZX"]
        out.append(("FD |AZX|", tick(n), n))
    return out


def evaluate():
    with gzip.open(RESULTS / "flights_proofs.json.gz", "rt") as stream:
        records = json.load(stream)["records"]
    with (RESULTS / "flights.csv").open(newline="") as stream:
        original = {(r["query"], int(r["month_or_0_for_year"])): r
                    for r in csv.DictReader(stream)}
    rows = []
    seen = set()
    for rec in records:
        st = rec["data"]
        who = st["query"], st["period"]
        require(who in original and who not in seen, who)
        seen.add(who)
        candidates = direct(st)
        raw = min(c[2] for c in candidates)
        ticks = min(c[1] for c in candidates)
        # Only compare against LP after fixing the direct bounds.
        lp = Q(rec["proof"]["joint_both"]["value"])
        ref = original[who]
        count, rounded = int(ref["answers"]), int(ref["joint_both"])
        require(count == st["answers"] and count <= raw <= rounded, who)
        require(rounded**SCALE <= 1 << ticks < (rounded + 1)**SCALE, who)
        rows.append(dict(query=who[0], month_or_0_for_year=who[1], answers=count,
                         simple_fd=int(ref["simple_fd"]), joint_both=rounded,
                         direct_log2_rounded=str(Q(ticks, SCALE)),
                         joint_both_log2=str(lp), exact_match=Q(ticks, SCALE) == lp,
                         direct_without_rounding=raw,
                         minimizing_rules=" | ".join(c[0] for c in candidates if c[1] == ticks)))
    require(len(seen) == len(original) == 52, "unexpected experiment size")
    return rows


if __name__ == "__main__":
    rows = evaluate()
    if sys.argv[1:] == ["--csv"]:
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    else:
        print("Equal rational log bounds:", sum(x["exact_match"] for x in rows), "/", len(rows))
        print("query | monthly median ratios (simple_fd, joint_both, unrounded direct) | year")
        for query in sorted({r["query"] for r in rows}):
            subset = [r for r in rows if r["query"] == query]
            monthly = [r for r in subset if r["month_or_0_for_year"] != 0]
            year, = [r for r in subset if r["month_or_0_for_year"] == 0]
            require(len(monthly) == 12, query)
            names = ("simple_fd", "joint_both", "direct_without_rounding")
            med = [float(median(Q(x[k], x["answers"]) for x in monthly)) for k in names]
            print(query, [round(y, 6) for y in med], [year[k] for k in names])
    require(all(r["exact_match"] for r in rows), "not all LP bounds equal the elementary bound")
