"""Verify all rounded budget statistics and rational LPs without downloading data.
The source counts and SQLite query results are inputs to this check. Run flights.py
to recompute both and to compare SQLite with a direct row-by-row implementation.
"""

import csv
import gzip
import json
import sys
from fractions import Fraction as F
from functools import lru_cache

from small_exact import ROOT, ensure

MODELS = ("sizes", "fd", "simple", "simple_fd", "staged", "joint_max", "joint_both", "all")
BIT_DEN = 256


@lru_cache(None)
def logup(n, p=1):
    ensure(n >= 1 and p in (1, 2))
    k = (n ** (BIT_DEN // p) - 1).bit_length()
    return str(F(k, BIT_DEN))


@lru_cache(None)
def integral_floor(v):
    f = F(v)
    ensure(f >= 0)
    target = 1 << f.numerator
    lo, hi = 0, 1 << (int(f) + 1)
    while hi - lo > 1:
        k = (lo + hi) // 2
        if k**f.denominator <= target:
            lo = k
        else:
            hi = k
    return lo


def model(stats, k):
    ensure(k in MODELS)
    caps = [[s, logup(n)] for s, n in sorted(stats["ndvs"].items())]
    fd = [] if k in ("sizes", "simple") else [entry.split(":") for entry in stats["fds"]]
    unrestricted = k in ("simple", "simple_fd", "all")
    conds = []
    if k not in ("sizes", "fd"):
        for tag, (deg, sq) in sorted(stats["moments"].items()):
            u, y = tag.split(":")
            joint = len(u) > 1
            if joint and k not in ("joint_max", "joint_both", "all"):
                continue
            if not unrestricted and not set(u) <= set("AZ"):
                continue
            conds.append([u, y, 0, logup(deg)])
            if not (joint and k == "joint_max"):
                conds.append([u, y, "1/2", logup(sq, 2)])
    # Both A|Z and Z|A are available. The FD graph stays acyclic.
    # All models with degree statistics allow cycles of statistics.
    # In the forward models A,Z form a single stage, before X,Y,P.
    return dict(vars="AZXYP", out="AXYP", caps=caps, fds=fd, norm=conds, cyclic=bool(conds))


def check(base=None):
    from verify import exact_lp, msk

    here = base or ROOT / "results"
    archive = json.loads(gzip.decompress((here / "flights_proofs.json.gz").read_bytes()))
    ensure(archive["source_counts"]["rows"] == {"flights": 336776, "weather": 26115})
    compact = 0
    table = []
    seen = set()
    for row in archive["records"]:
        st = row["data"]
        label = st["query"]
        period = st["period"]
        ensure(
            0 <= period <= 12
            and label
            in ("temperature_humidity", "dest_temperature", "dest_visibility", "dest_weather_pair")
        )
        ensure((label, period) not in seen)
        seen.add((label, period))
        fds = ["AZ:P"] + (["AZ:Y"] if label == "temperature_humidity" else [])
        ensure(st["fds"] == fds and all(st["moments"][fd][0] == 1 for fd in fds))
        lo = st["answers"]
        ensure(0 < lo <= st["full_rows"])
        t = dict(
            query=label,
            month_or_0_for_year=period,
            FX=st["ndvs"]["AZX"],
            RY=st["ndvs"]["AZY"],
            RP=st["ndvs"]["AZP"],
            full=st["full_rows"],
            answers=lo,
        )
        for k in MODELS:
            cert = row["proof"][k]
            m = model(st, k)
            ensure(m == cert["model"])
            value = exact_lp(cert, {})
            ub = integral_floor(str(value))
            ensure(ub**value.denominator <= 1 << value.numerator < (ub + 1) ** value.denominator)
            ensure(ub >= lo)
            t[k] = ub
            if k in ("simple_fd", "all"):
                continue
            block = cert["blocks"]
            names = m["vars"]
            ensure(all(0 < b < 32 and F(w) > 0 for b, w in block))

            def charge(e, block=block, names=names):
                mask = msk(names, e)
                return sum((F(w) for b, w in block if b & mask), F(0))

            ensure(charge(m["out"]) == value)
            ensure(all(charge(e) <= F(a) for e, a in m["caps"]))
            ensure(all(charge(u + y) == charge(u) for u, y in m["fds"]))
            ensure(all(charge(u + y) + (F(c) - 1) * charge(u) <= F(a) for u, y, c, a in m["norm"]))
            compact += 1
        ensure(t["sizes"] >= t["simple"] >= t["simple_fd"] >= t["all"])
        ensure(
            t["sizes"] >= t["fd"] >= t["staged"] >= t["joint_max"] >= t["joint_both"] >= t["all"]
        )
        ensure(t["staged"] >= t["simple_fd"])
        table.append(t)
    ensure(len(seen) == 52 and compact == 312)
    # Use months for the medians. The four annual cases are reported separately.
    summary = {}
    for q in sorted({r["query"] for r in table}):
        local = [d for d in table if d["query"] == q and d["month_or_0_for_year"] != 0]
        annual = next(d for d in table if d["query"] == q and not d["month_or_0_for_year"])

        def ratios(k, local=local):
            val = sorted(F(v[k], v["answers"]) for v in local)
            return [round(float(x), 4) for x in [val[0], (val[5] + val[6]) / 2, val[-1]]]

        summary[q] = dict(
            monthly_min_median_max={k: ratios(k) for k in MODELS},
            joint_beats_simple=sum(v["joint_both"] < v["simple"] for v in local),
            joint_beats_simple_fd=sum(v["joint_both"] < v["simple_fd"] for v in local),
            joint_beats_staged=sum(v["joint_both"] < v["staged"] for v in local),
            joint_l2_gain=sum(v["joint_both"] < v["joint_max"] for v in local),
            annual=annual,
        )
    return dict(
        sqlite=archive["sqlite"],
        input=archive["source_counts"],
        source=archive["url"],
        sha256=archive["sha256"],
        periods="12 months plus year",
        cases=len(table),
        full_certificates=len(table) * len(MODELS),
        compact_coverage_matches=compact,
        rounding="all base-2 log budgets rounded up to a multiple of 1/256 bit, integer bounds floored",
        summary=summary,
    ), table


if __name__ == "__main__":
    summary, table = check()
    ensure(summary == json.loads((ROOT / "results/flights.json").read_text()))
    with (ROOT / "results/flights.csv").open() as stream:
        expected = list(csv.DictReader(stream))
    ensure(expected == [{k: str(x) for k, x in row.items()} for row in table])
    if "--audit" in sys.argv:
        print("PASS 416 LP certificates and 312 constructive matches on 52 flight records")
    else:
        print(json.dumps(summary, indent=1))
