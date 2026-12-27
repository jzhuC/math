"""Recompute the nycflights13 experiment using SQLite and the entropy LPs.
An explicit --download or a verified local archive is required. No package
from the data archive is installed or imported.
"""

import argparse
import csv
import gzip
import hashlib
import json
import sqlite3
import tarfile
from collections import Counter, defaultdict
from io import BytesIO, TextIOWrapper
from itertools import combinations
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

from compact import compact_fd, compact_norm
from cones import make_cert
from flight_verify import MODELS, check, integral_floor, model
from small_exact import ROOT, ensure

URL = "https://files.pythonhosted.org/packages/a1/6a/ce6fe2de399a54e1fc4c4b60c61987854974b936bab6d0f6444bc76939db/nycflights13-0.0.3.tar.gz"
SHA = "d9ef2f5cf1bebca7e30b4daf69dcd7a8fd71f25b7196f5dc489879ad7e3e8a37"
PREFIX = "nycflights13-0.0.3/nycflights13/data/"
SCOPES = ["AZX", "AZY", "AZP"]
QUERIES = {
    "temperature_humidity": ("temp", "humid"),
    "dest_temperature": ("dest", "temp"),
    "dest_visibility": ("dest", "visib"),
    "dest_weather_pair": ("dest", "temp_humid"),
}
SQL = "SELECT DISTINCT A,X,Y,P FROM FX JOIN RY USING(A,Z) JOIN RP USING(A,Z)"


def read(raw):
    ensure(hashlib.sha256(raw).hexdigest() == SHA)
    src = defaultdict(lambda: defaultdict(set))
    weather = set()
    missing = Counter()
    c = Counter()
    with tarfile.open(fileobj=BytesIO(raw), mode="r:gz") as data:
        z = data.extractfile(PREFIX + "flights.csv.zip").read()
        with ZipFile(BytesIO(z)) as csvfile:
            rows = csv.DictReader(TextIOWrapper(csvfile.open("flights.csv"), encoding="utf8"))
            for r in rows:
                c["flights"] += 1
                a, t = r["origin"], r["time_hour"]
                m = int(r["month"])
                ensure(
                    a
                    and t
                    and r["carrier"]
                    and r["dest"]
                    and all(r[v] != "NA" for v in ("carrier", "dest", "time_hour", "origin"))
                )
                for col in ("carrier", "dest"):
                    src[m][col].add((a, t, r[col]))
        for r in csv.DictReader(
            TextIOWrapper(data.extractfile(PREFIX + "weather.csv"), encoding="utf8")
        ):
            c["weather"] += 1
            a, t = r["origin"], r["time_hour"]
            ensure(a and t and "NA" not in (a, t) and (a, t) not in weather)
            weather.add((a, t))
            m = int(r["month"])
            if all(r[f] not in ("NA", "") for f in ("temp", "humid")):
                src[m]["temp_humid"].add((a, t, r["temp"] + "|" + r["humid"]))
            for col in ("temp", "humid", "visib"):
                if r[col] in ("NA", ""):
                    missing[col] += 1
                else:
                    src[m][col].add((a, t, r[col]))
    ensure(c == dict(flights=336776, weather=26115))
    for m, group in list(src.items()):
        for name, entries in group.items():
            src[0][name].update(entries)
    return src, dict(rows=dict(c), distinct_weather_keys=len(weather), missing=dict(missing))


def summarize(tab):
    # Record exact support counts and degree moments for all subsets.
    ndvs = {}
    moments = {}
    for e, rows in zip(SCOPES, tab):
        for k in [1, 2, 3]:
            for sub in combinations(e, k):
                s = "".join(sub)
                idx = [e.index(i) for i in s]
                proj = rows if k == 3 else {tuple(r[i] for i in idx) for r in rows}
                ndvs[s] = min(ndvs.get(s, len(proj)), len(proj))
                if k < 2:
                    continue
                for det in [*sub, "AZ"]:
                    if not set(det) < set(sub):
                        continue
                    head = "".join(v for v in sub if v not in det)
                    target = det + ":" + head
                    ii = [s.index(i) for i in det]
                    degrees = Counter(tuple(r[i] for i in ii) for r in proj)
                    data = (max(degrees.values()), sum(i * i for i in degrees.values()))
                    if target in moments:
                        data = tuple(map(min, zip(data, moments[target])))
                    moments[target] = data
    return dict(ndvs=ndvs, moments=moments)


def execute(tab):
    db = sqlite3.connect(":memory:")
    db.execute("PRAGMA temp_store=MEMORY")
    for name, s, rows in zip(["FX", "RY", "RP"], SCOPES, tab):
        cols = ",".join(s)
        db.execute(f"CREATE TABLE {name} ({cols}, PRIMARY KEY({cols})) WITHOUT ROWID")
        db.executemany(f"INSERT INTO {name} VALUES (?,?,?)", sorted(rows))
    full = db.execute("SELECT COUNT(*) FROM FX JOIN RY USING(A,Z) JOIN RP USING(A,Z)").fetchone()[0]
    count = db.execute("SELECT COUNT(*) FROM (" + SQL + ")").fetchone()[0]
    plan = [x[3] for x in db.execute("EXPLAIN QUERY PLAN " + SQL)]
    db.close()
    # Independent enumeration using the verified weather key.
    P = {(a, t): p for a, t, p in tab[-1]}
    by_time = defaultdict(list)
    for a, t, y in tab[1]:
        by_time[a, t].append(y)
    ensure(len(P) == len(tab[2]))
    out = set()
    path = 0
    for a, t, x in tab[0]:
        if (a, t) in P:
            for y in by_time[a, t]:
                out.add((a, x, y, P[a, t]))
                path += 1
    ensure(len(out) == count and full == path)
    return full, count, plan


def compute(stats, kind):
    M = model(stats, kind)
    cert = make_cert(M)
    if kind in ("sizes", "fd"):
        ans, blocks, _ = compact_fd(M)
    elif kind in ("staged", "joint_max", "joint_both", "simple"):
        ans, blocks = compact_norm(M)
    else:
        return cert
    ensure(str(ans) == cert["value"], kind)
    cert["blocks"] = [[s, str(w)] for s, w in sorted(blocks.items())]
    return cert


def experiment(raw):
    src, info = read(raw)
    records = []
    plans = set()
    for period in [*range(1, 13), 0]:
        for q, (y, p) in QUERIES.items():
            tab = [src[period][v] for v in ("carrier", y, p)]
            full, cnt, route = execute(tab)
            plans.add(tuple(route))
            st = summarize(tab)
            st.update(
                query=q,
                period=period,
                fds=["AZ:P"] + (["AZ:Y"] if y != "dest" else []),
                full_rows=full,
                answers=cnt,
            )
            proof = {k: compute(st, k) for k in MODELS}
            records.append(dict(data=st, proof=proof))
            print(
                q,
                period,
                full,
                cnt,
                [integral_floor(p["value"]) for p in proof.values()],
                flush=True,
            )
    pack = dict(
        url=URL,
        sha256=SHA,
        source_counts=info,
        sql=SQL,
        sqlite=sqlite3.sqlite_version,
        plans=sorted(plans),
        records=records,
    )
    return pack


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive", type=Path)
    src.add_argument("--download", action="store_true")
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    if args.download:
        with urlopen(URL, timeout=60) as stream:
            raw = stream.read()
    else:
        raw = args.archive.read_bytes()
    archive = experiment(raw)
    base = args.out
    base.mkdir(exist_ok=True, parents=True)
    (base / "flights_proofs.json.gz").write_bytes(
        gzip.compress(json.dumps(archive, separators=(",", ":")).encode(), mtime=0)
    )
    summary, table = check(base)
    (base / "flights.json").write_text(json.dumps(summary, indent=1) + "\n")
    with (base / "flights.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
