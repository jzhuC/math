# GitHub publication checklist

Complete the items below before making the repository public.

1. Replace the author, affiliation, email, and ORCID placeholders in
   `preprints/projection-join-bounds/paper/main.tex` and
   `preprints/projection-join-bounds/CITATION.cff`.
2. Replace the GitHub account and repository placeholders in the manuscript
   family's `CITATION.cff`.
3. Choose a code and documentation license. Add the resulting `LICENSE` file
   and update the license field in `CITATION.cff`.
4. Enter `preprints/projection-join-bounds/` and rebuild with `bash build.sh`.
5. Run `python3 -BSO paper_check.py --logs` there.
6. Run `sha256sum -c SHA256SUMS` and `bash verify.sh --lean` there.
7. Inspect `git diff --cached` and search for local paths or private data.
8. Create the public GitHub repository without initializing a second README,
   license, or `.gitignore` there.
9. Push `main`, then push the annotated release tag for the current release.
10. Open the GitHub release page and attach `preprints/projection-join-bounds/paper/main.pdf` only if a second
    downloadable copy is useful. The tagged repository already contains it.

The public release must describe itself as a research draft until the author
metadata and venue status are finalized. GitHub publication does not imply
peer review, acceptance, or a DOI.

