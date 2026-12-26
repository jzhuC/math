"""Post-hoc, family-specific conditional counting baseline.

This is deliberately outside the fixed scalar calculus in PROTOCOL.md.
Only schema, pair cardinalities and the guarded FD are needed.
The verification reads exact rational LP optima after fixing this formula.
"""

import argparse
import csv
from fractions import Fraction as F
from math import prod
from pathlib import Path

from audit import ROOT, formatted, require


def direct(k, shape, binary_size):
    require(binary_size >= 1 and binary_size.bit_count() == 1, "power of two")
    r = binary_size.bit_length() - 1
    if shape == "path" or k % 2 == 0:
        return "path matching", F((k + 1) // 2 * r)
    # In an odd cycle bound the square of the result using pairwise
    # disjoint edges twice, once on the roots and once with both leaves.
    m = k // 2
    first = [(i, i + 1) for i in range(1, 2 * m, 2)]
    second = [(i, i + 1) for i in range(0, 2 * m + 1, 2)]
    require(sorted(i for e in first for i in e) == list(range(1, k)), "first matching")
    require(sorted(i for e in second for i in e) == list(range(k + 1)), "second matching")
    roots = prod(binary_size for _ in first)
    weighted = prod(binary_size for _ in second)
    return "conditional Cauchy-Schwarz", F((roots * weighted).bit_length() - 1, 2)


def report(folder):
    records = []
    with (folder / "instances.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            method, v = direct(int(row["k"]), row["shape"], int(row["binary_size"]))
            require(v == F(row["packing"]) == F(row["shannon"]), row["case"], "direct bound")
            records.append(
                {
                    "case": row["case"],
                    "method": method,
                    "direct_bits": str(v),
                    "packing_bits": row["packing"],
                    "equal": True,
                }
            )
    require(len(records) == 60, "case count")
    return formatted(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    parser.add_argument("--csv", action="store_true")
    arg = parser.parse_args()
    text = report(arg.out)
    if arg.csv:
        print(text, end="")
    else:
        require(text == (ROOT / "results/direct_count.csv").read_text(), "direct-count report")
        print("PASS 60/60 matched by a family-specific argument after inspecting the design")
