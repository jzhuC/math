<<<<<<< HEAD
# Projection and Join Size Bounds

This repository contains one research manuscript and its supporting proof
artifacts for projected conjunctive queries under acyclic functional
dependencies.

The repository follows a manuscript-family layout. The paper-specific files
live under [`preprints/projection-join-bounds/`](preprints/projection-join-bounds/).
The root catalogue records the scope and verification status without treating
the draft as a peer-reviewed publication.

## Navigate the repository

- [Contents](CONTENTS.md) lists the manuscript family and its deliverables.
- [Manuscript family](preprints/projection-join-bounds/README.md) contains the
  PDF, TeX sources, artifact code, experiments, and review notes.
- [Lean catalogue](lean/README.md) records the available formal files and their
  scope.
- [Release history](history.md) records public revisions.
- [Overview](overview.md) summarizes the mathematical result and its limits.

## Verification entry point

Run the following from the manuscript directory.

```bash
cd preprints/projection-join-bounds
sha256sum -c SHA256SUMS
bash verify.sh
```

The release contains exact certificates and reproducibility scripts. The
experiments validate implementations and finite instances. They do not replace
the mathematical proofs of the asymptotic statements.

## Status

This is a public research draft. It has not been accepted or peer reviewed.
The repository preserves versioned releases and records known verification
limits in the manuscript-family README.
=======
# Math

A catalog of mathematical research, formalization, and reproducible preprints.

## Families

- [Projection and Join Bounds](preprints/projection-join-bounds/) — exact bounds and certificates for projected conjunctive queries under acyclic functional dependencies.
- [Lean formalization](lean/) — Lean sources and formalization metadata associated with the catalog.

See [CONTENTS.md](CONTENTS.md), [overview.md](overview.md), and [history.md](history.md) for the catalog map and release notes.

## Repository layout

```text
math/
├── README.md
├── CONTENTS.md
├── overview.md
├── history.md
├── lean/
└── preprints/
    └── projection-join-bounds/
```

This repository is a catalog. Each preprint family keeps its paper, artifact, experiments, review material, and citation metadata together.
>>>>>>> origin/main
