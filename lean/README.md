# Lean catalogue

This directory follows the repository-level formalization catalogue pattern.
The manuscript-specific Lean sources remain authoritative in
[`preprints/projection-join-bounds/artifact/formal/`](../preprints/projection-join-bounds/artifact/formal/).
The files under `ProjectionJoinBounds/` link to those sources so that the
catalogue has stable names without maintaining duplicate proofs.

## Files and scope

| File | Scope | Limit |
| --- | --- | --- |
| `ProjectionJoinBounds/Dominance.lean` | Integer block domination and the sparse packing construction | Does not formalize the real-valued asymptotic argument |
| `ProjectionJoinBounds/Five.lean` | Arithmetic for the five-variable certificate and short copy identities | Uses the symmetrized extension assumptions |

Run the manuscript-specific Lean check from its family directory.

```bash
cd ../preprints/projection-join-bounds
bash artifact/src/lean.sh
```

The current host may require Lean 4.19.0 with the bundled `Std` library.
