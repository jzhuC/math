"""Generate all test results from the frozen design and run the independent checker."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import platform
import sqlite3
import sys
import warnings
from pathlib import Path
from time import perf_counter_ns

for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
ROOT = Path(__file__).resolve().parent
for source in (ROOT.parent / "artifact/src", ROOT.parent.parent / "src"):
    if (source / "compact.py").exists() and (source / "cones.py").exists():
        sys.path.insert(0, str(source))
        break
else:
    raise SystemExit("Put compact.py and cones.py under conference/artifact/src")
import numpy
import scipy
from compact import fd_lp
from cones import elemental, mask, recover, solve, stats
from scipy.optimize import OptimizeWarning

from audit import PROTOCOL, audit, write_summary
from workload import cases, check, cq, label, materialize

# SciPy forwards threads=1 to HiGHS and warns about the extra keyword.
warnings.filterwarnings(
    "ignore", message="Unrecognized options detected.*threads.*", category=OptimizeWarning
)


def solve_one(m, kind):
    """Each timed construction builds its coefficient matrix from scratch."""
    if kind == "shannon":
        elemental.cache_clear()
    start = perf_counter_ns()
    if kind == "shannon":
        n = len(m["vars"])
        ncols = 2**n - 1
        rows = stats(m) + elemental(n)
        obj = {mask(m["vars"], m["out"]): 1}
    elif kind == "packing":
        B, rows, obj = fd_lp(m)
        ncols = len(B)
    else:
        check(kind in ("visible", "full"))
        target = m["out"] if kind == "visible" else m["vars"]
        ncols = len(target)
        obj = {i + 1: 1 for i in range(ncols)}
        rows = [
            (("cap", j), {i + 1: 1 for i, v in enumerate(target) if v in s}, b)
            for j, (s, b) in enumerate(m["caps"])
        ]
        rows.extend((("nonneg", i), {i: -1}, 0) for i in obj)
    sol = solve(ncols, rows, obj, opts={"threads": 1})
    stop = perf_counter_ns()
    v, x, d = recover(ncols, rows, obj, sol)
    finish = perf_counter_ns()
    cert = dict(
        value=str(v),
        primal=list(map(str, x)),
        dual=[[list(r[0]), str(w)] for r, w in zip(rows, d, strict=True) if w],
    )
    if kind == "packing":
        cert["supports"] = B
    metrics = dict(
        method=kind,
        columns=ncols,
        rows=len(rows),
        construct_solve_ns=stop - start,
        reconstruct_check_ns=finish - stop,
    )
    return cert, metrics


def run(out):
    check(
        hashlib.sha256((ROOT / "PROTOCOL.md").read_bytes()).hexdigest() == PROTOCOL,
        "changed protocol",
    )
    out.mkdir(exist_ok=True, parents=True)
    dataset = []
    for case in cases():
        finite = materialize(case)
        m = cq(case, finite["counts"])
        record = dict(case=list(case), finite=finite, model=m)
        for kind in ("full", "visible"):
            record[kind] = solve_one(m, kind)[0]
        dataset.append(record)
    print("SQLite materializations and single-step cover LPs complete", flush=True)
    samples = []
    methods = ["packing", "shannon"]
    for trial in range(6):
        for i, record in enumerate(dataset):
            keys = methods if (trial + i) % 2 == 0 else list(reversed(methods))
            for position, kind in enumerate(keys):
                cert, metrics = solve_one(record["model"], kind)
                if trial == 0:
                    record[kind] = cert
                else:
                    check(record[kind]["value"] == cert["value"], kind, "nondeterministic optimum")
                    samples.append(
                        dict(case=label(record["case"]), trial=trial, order=position + 1, **metrics)
                    )
            check(record["packing"]["value"] == record["shannon"]["value"], record["case"])
        print("Completed", f"timed pass {trial}" if trial else "untimed pass", flush=True)
    encoded = json.dumps(dataset, separators=(",", ":")).encode()
    (out / "witnesses.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
    with (out / "times.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(samples[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(samples)
    info = dict(
        protocol_sha256=PROTOCOL,
        python=platform.python_version(),
        scipy=scipy.__version__,
        numpy=numpy.__version__,
        sqlite=sqlite3.sqlite_version,
        machine=platform.machine(),
        thread_limit=1,
        solver="SciPy HiGHS dual simplex",
        timing="shared CPU, one warmup pass and five timed passes",
    )
    if Path("/proc/cpuinfo").is_file():
        info["cpu"] = next(
            (
                s.split(":", 1)[-1].strip()
                for s in Path("/proc/cpuinfo").read_text().splitlines()
                if s.startswith("model name")
            ),
            "unknown",
        )
    (out / "environment.json").write_text(json.dumps(info, indent=2) + "\n")
    write_summary(out)
    audit(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "rerun")
    run(parser.parse_args().out)
