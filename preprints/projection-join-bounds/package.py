"""Repack exactly the review sources, proofs, observations and manuscript."""

import argparse
import re
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent
NAME = "Projection-Join-Bounds"
SUFFIXES = {
    "paper": {".md", ".tex", ".dtx", ".ins", ".bib", ".pdf", ".sty", ".cls", ".bst", ".json"},
    "review": {".md", ".txt", ".json"},
    "artifact": {".json", ".gz", ".md", ".txt", ".py", ".lean", ".sh", ".csv"},
    "experiments": {".md", ".py", ".json", ".gz", ".csv"},
}
FILES = (
    "README.md",
    "审阅说明.md",
<<<<<<< HEAD
    "CITATION.cff",
=======
>>>>>>> origin/main
    "build.sh",
    "verify.sh",
    "rebuild.sh",
    "paper_check.py",
    "requirements.txt",
    "package.py",
)


def collect():
    names = list(FILES)
    for d, extensions in SUFFIXES.items():
        for p in sorted((ROOT / d).rglob("*")):
            parts = p.relative_to(ROOT).parts
            if any(v.startswith(".") or v in ("__pycache__", "rerun", "build") for v in parts):
                continue
            if p.is_file() and p.suffix in extensions:
                names.append(p.relative_to(ROOT).as_posix())
    output = {}
    for name in sorted(names):
        p = ROOT / name
        if p.is_symlink() or p.stat().st_size == 0:
            raise ValueError("unsafe or empty file", name)
        body = p.read_bytes()
        if p.suffix == ".md":
            for url in re.findall(r"\]\(([^()\n]+)\)", body.decode()):
                if "://" not in url and not url.startswith("#"):
                    dst = (p.parent / url.split("#")[0]).resolve().relative_to(ROOT)
                    if dst.as_posix() not in names and not any(
                        Path(n).is_relative_to(dst) for n in names
                    ):
                        raise ValueError("missing internal file", url, name)
        if p.suffix not in (".pdf", ".gz") and b"/home/" in body and name != "package.py":
            raise ValueError("local path in distributable", name)
        output[name] = body
    output["SHA256SUMS"] = "".join(
        f"{sha256(d).hexdigest()}  {n}\n" for n, d in output.items()
    ).encode()
    return output


def write(path):
    if path.suffix != ".zip":
        raise ValueError("expected .zip")
    items = collect()
    with ZipFile(path, "w", compression=ZIP_DEFLATED, compresslevel=9) as z:
        for n, data in items.items():
            item = ZipInfo(NAME + "/" + n, (2026, 12, 26, 0, 0, 0))
            item.create_system = 3
            item.external_attr = (0o100755 if n.endswith(".sh") else 0o100644) << 16
            z.writestr(item, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(path) as z:
        if z.testzip() or len(z.namelist()) != len(items):
            raise ValueError("ZIP replay failed")
        for n, data in items.items():
            if z.read(NAME + "/" + n) != data:
                raise ValueError("mismatch", n)
    print("Archive entries", len(items))
    print(sha256(path.read_bytes()).hexdigest(), path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    write(parser.parse_args().destination)
