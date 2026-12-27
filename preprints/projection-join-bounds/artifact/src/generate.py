"""Rebuild certificates from the manuscript models with SciPy/HiGHS."""

import argparse
import json
from pathlib import Path

from cones import dump, make_cert
from shannon_witness import produce
from small_exact import ROOT
from symmetric import certify


def generate(out):
    out.mkdir(parents=True, exist_ok=True)
    for name in ["five", "seven", "eight", "packing"]:
        model = json.loads((ROOT / "examples" / (name + ".json")).read_text())
        c = make_cert(model)
        dump(out / (name + "_shannon.json"), c)
        print(name, c["value"], len(c["dual"]))
        if name == "packing":
            dump(out / "packed.json", produce(model))
    for m in [2, 3]:
        c = certify(m, out / ("copies_" + str(m) + ".json"))
        print("copies", m, c["value"], len(c["identity"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    generate(parser.parse_args().out)
