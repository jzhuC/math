# Template provenance

The [PVLDB volume 20 formatting page](https://www.vldb.org/2027/formatting-guidelines.html) links to the [official VLDB template](https://github.com/vldbproceedings/VLDB-Template/tree/39c95f5c6fcbe652a83be24e4eff8f2134cd3fbc). This draft uses three unmodified files from that commit. Keep the three files together and invoke the build in this directory so they take precedence over the system installation.

| File | Source | SHA-256 |
| --- | --- | --- |
| acmart.cls | ACM article class 2.19, 27 June 2026 | 2f949e6e3f2a79f2cdc218b9dcdbaa7dd451adb4ee0be1af6dc7ebe00b318ea7 |
| pvldb.sty | PVLDB 20 style 1.0, 6 July 2026 | 52ad3948f3231b31d2ac90f470c1759e7f96add7b577ec4e267dfbdc87fc4eb2 |
| ACM-Reference-Format.bst | Bibliography style from the same bundle | 0590db3b8d255a3af91982ab710f3ace5fcaa52434020c9af8a4f141b00b68f3 |

The class header refers to the original source. The included [acmart.dtx](acmart-source/acmart.dtx) was obtained from the [ACM class repository](https://github.com/borisveytsman/acmart/blob/09591c6ac1f63a85045035a1fb7c8c1fdb8b30a6/acmart.dtx). Its SHA-256 is `4e2fd29fc8a45c3d02facb616ed29954d7932891883185460bf374303036f3e1`. Running `pdflatex acmart.ins` in a scratch copy of [acmart-source](acmart-source/) under TeX Live 2026 generated a byte-for-byte match with the class in this template. The class is distributed under the LaTeX Project Public License, version 1.3 or later. [lppl.tex](acmart-source/lppl.tex) is the license text from the TeX Live LaTeX base distribution. The installer and the BibTeX style identify themselves as public domain. The PVLDB-specific style retains its upstream notices.

The standard toolchain is pdfLaTeX and BibTeX, with Libertine, Inconsolata, newtx and the regular ACM class dependencies. A complete TeX Live 2026 distribution supports these. In a scratch copy of the manuscript directory one may run

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The [template's instructions](https://github.com/vldbproceedings/VLDB-Template/blob/39c95f5c6fcbe652a83be24e4eff8f2134cd3fbc/README.md) specify `sigconf, nonacm`, `\usepackage{pvldb}` just after the class, and `\vldbtopmatter` just after `\maketitle`. DOI and page placeholders may remain for review. The availability URL may be empty until a public release exists. The style renders its availability block if the URL is supplied. Before submitting, update the author information, artifact link if applicable, disclosure and any metadata required by the then-current [submission guidelines](https://www.vldb.org/2027/submission-guidelines.html). The reference and license text rendered by the template do not indicate that this draft has been accepted.
