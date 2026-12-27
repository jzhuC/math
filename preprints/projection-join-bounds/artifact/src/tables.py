"""Cross-check the measurements and the printed tables. No solver."""

import csv
import json
import re
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from statistics import median

from small_exact import ROOT, ensure

TOP = ROOT.parent
TEXT = (TOP / "paper/experiments.tex").read_text()
SYNTHETIC = TOP / "experiments/results"


def csv_rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def tab(name):
    raw = TEXT.split("\\label{tab:" + name + "}")[1].split("\\bottomrule")[0]
    return [
        list(map(str.strip, line.rstrip("\\").split("&")))
        for line in raw.replace(r"\midrule", "").splitlines()
        if line.endswith("\\\\") and "&" in line
    ]


def measurements():
    timing = tab("time")[-5:]
    summary = json.loads((SYNTHETIC / "summary.json").read_text())
    by = {(d["k"], d["method"]): d for d in summary["timings"]}
    for k, printed in enumerate(timing, 3):
        comps = [by[k, t] for t in ("shannon", "packing")]
        times = [
            f"{r[field]:.2f}"
            for field in ("construct_solve_ms", "reconstruct_check_ms")
            for r in comps
        ]
        ensure(printed == [str(k)] + times, k, printed, times)
    expected = tab("cases")[-6:]
    ensure(len(expected) == 6 and len(timing) == 5, "missing table rows")
    raw = csv_rows(SYNTHETIC / "instances.csv")

    def bucket(r):
        if r["shape"] == "path":
            return 4
        if int(r["k"]) % 2 == 0:
            return 3
        return "LHM".index(r["slice"])

    strict = [r for r in raw if F(r["gain_bits"]) > 0]
    ensure(
        {min(F(r["gain_bits"]) for r in strict), max(F(r["gain_bits"]) for r in strict)}
        == {F(1, 2), F(2)}
    )
    for j, (_, n, g, t) in enumerate(expected):
        cases = [r for r in raw if j == 5 or bucket(r) == j]
        count = sum(F(r["gain_bits"]) > 0 for r in cases)
        ensure([int(n), int(g), int(t)] == [len(cases), count, len(cases) - count])
    ensure(
        sum(
            2 ** F(r["packing"]).numerator == int(r["answers"]) ** F(r["packing"]).denominator
            for r in raw
        )
        == 28
    )
    ex = next(r for r in raw if r["case"] == "c3-4-H")
    ensure(
        [ex[s] for s in ["join_rows", "answers", "recursive_agm_fd", "packing"]]
        == ["256", "16", "8", "6"]
    )
    flights = csv_rows(ROOT / "flight_baseline.csv")
    for r in flights:
        ensure(r["exact_match"] == "True" and r["direct_log2_rounded"] == r["joint_both_log2"])
    monthly = [
        r for r in flights if r["query"] == "dest_weather_pair" and int(r["month_or_0_for_year"])
    ]
    ratio = lambda key: median(F(int(r[key]), int(r["answers"])) for r in monthly)
    med = [f"{float(ratio(k)):.3f}" for k in ("simple_fd", "joint_both")]
    ensure("from " + med[0] + " to " + med[1] in TEXT, med)
    ensure(
        Counter(r["query"] for r in flights if int(r["joint_both"]) < int(r["simple_fd"]))
        == {"dest_weather_pair": 13}
    )
    import gzip

    with gzip.open(ROOT / "results/flights_proofs.json.gz", "rt") as f:
        records = json.load(f)["records"]
    ensure(all(r["proof"]["joint_both"]["value"] == r["proof"]["all"]["value"] for r in records))
    ensure(
        all(
            (r["proof"]["joint_both"]["value"] != r["proof"]["simple_fd"]["value"])
            == (r["data"]["query"] == "dest_weather_pair")
            for r in records
        )
    )
    annual = next(
        r["data"]
        for r in records
        if not r["data"]["period"] and r["data"]["query"] == "dest_weather_pair"
    )
    m = annual["moments"]
    ensure(isqrt(m["AZ:X"][1] * m["AZ:Y"][1]) == 1980523)
    tests = json.loads((ROOT / "results/plan8.json").read_text())["tests"]
    for key in ("cases", "original_distinct", "prefix_distinct", "disjoint_scan"):
        ensure(f"{tests[key]:,}" in TEXT)


def references():
    keys = re.findall(r"@\w+\{([^,]+),", (TOP / "paper/refs.bib").read_text())
    ensure(len(keys) == len(set(keys)))
    contents = "\n".join(p.read_text() for p in (TOP / "paper").glob("*.tex"))
    used = {
        k
        for group in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^{}]+)\}", contents)
        for k in group.split(",")
    }
    ensure(set(keys) == used, "unused or missing citation", set(keys) ^ used)
    ensure("Michael Chow" in (TOP / "paper/refs.bib").read_text())
    print("PASS", len(keys), "unique citation keys, no unused or missing entry")


if __name__ == "__main__":
    measurements()
    print("PASS printed synthetic counts, timing medians, real-data controls and Q8 counts")
    references()
