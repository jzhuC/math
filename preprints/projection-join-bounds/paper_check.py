"""Verify official template hashes, citation block, PDF page budget and fonts.
Requires Poppler. Use --logs to inspect a fresh local build too.
"""

import argparse
import json
import re
import subprocess
from hashlib import sha256
from pathlib import Path

root = Path(__file__).resolve().parent
paper = root / "paper"
pdf = paper / "main.pdf"


def ensure(ok, *why):
    if not ok:
        raise ValueError(why)


def output(*args):
    return subprocess.run(
        [*args, str(pdf)], check=True, stdout=subprocess.PIPE, encoding="utf-8"
    ).stdout


def qa(logs):
    meta = json.loads((paper / "template.json").read_text())
    for name, digest in meta["files"].items():
        ensure(sha256((paper / name).read_bytes()).hexdigest() == digest, name)
    main = (paper / "main.tex").read_text()
    ensure(
        r"\documentclass[sigconf, nonacm]{acmart}" in main
        and r"\usepackage{pvldb}" in main
        and r"\vldbtopmatter" in main,
        "top matter",
    )
    ensure(r"\bibliographystyle{ACM-Reference-Format}" in main)
    for fname in re.findall(r"\\input\{([^}]+)\}", main):
        ensure((paper / (fname + ".tex")).is_file(), fname)
    text = subprocess.check_output(["pdftotext", "-raw", str(pdf), "-"]).decode()
    pages = [s for s in text.split("\f") if s.strip()]
    pagecount = int(re.search(r"Pages:\s+(\d+)", output("pdfinfo"))[1])
    ensure(pagecount == len(pages))
    refs = [i for i, p in enumerate(pages, 1) if "\nREFERENCES\n" in p]
    ensure(len(refs) == 1 and refs[0] <= 12, "reference section starts after page 12", refs)
    before, after = text.split("\nREFERENCES\n")
    ensure("ACKNOWLEDGMENTS" in before and "OpenAI Codex" in before)
    ensure("PVLDB Reference Format" in pages[0] and "Creative Commons" in pages[0])
    ensure("??" not in text, "unresolved reference")
    ensure(
        [int(n) for n in re.findall(r"(?m)^\[(\d+)\]\s", after.replace("\f", "\n"))]
        == list(range(1, 27)),
        "numbered bibliography",
    )
    fonts = output("pdffonts").splitlines()[2:]
    ensure(
        fonts and all(f.split()[-5] == "yes" and "Type 3" not in f for f in fonts), "font embedding"
    )
    if logs:
        b = root / "build"
        ensure((b / "main.pdf").read_bytes() == pdf.read_bytes(), "PDF not from this build")
        log = (b / "main.log").read_text(errors="replace")
        ensure(
            not re.search(
                r"Overfull|Missing character|Warning:|undefined references|multiply defined", log
            ),
            "TeX diagnostics",
        )
        ensure("Warning--" not in (b / "bibtex.log").read_text(), "BibTeX warning")
        ensure("2.19" in log and "pvldb.sty" in log, "version and style")
    return dict(
        template_commit=meta["upstream_commit"],
        verified_files=len(meta["files"]),
        pdf_pages=pagecount,
        reference_start=refs[0],
        last_body_page_including_acknowledgments=before.count("\f") + 1,
        bibliography_entries=26,
        embedded_fonts=len(fonts),
        checks_include_build_log=logs,
        text_sha256=sha256(text.encode()).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--logs", action="store_true")
    print(json.dumps(qa(p.parse_args().logs), indent=2))
