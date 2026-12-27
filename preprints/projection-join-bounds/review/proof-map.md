# What the review package establishes

This note accompanies **Projection and Join Size Bounds under Acyclic Dependencies**. It describes internal, AI-assisted review. It does not report external expert approval. The companion files [literature.md](literature.md) and [bibliography.md](bibliography.md) cover different questions. The former evaluates related technical claims and includes a few optional observations outside the paper. The latter checks metadata on the editorial snapshot. Both are working notes.

## Results and evidence

| Manuscript claim | Main reasoning | Independent checks and boundary |
|---|---|---|
| Lemma 2.1 | A witness per answer, rational approximation, joint types, removing rows to enforce every FD and every cap, then taking products | The proof controls all projected coordinates. No finite enumeration is an argument for closure or asymptotic attainability. |
| Theorem 3.1 and Proposition 3.2 | Charge each visible increment once to a set intersecting its support, then traverse forced hidden predecessors | [Lean integer theorem](../artifact/formal/Dominance.lean). The real version and table rounding are proved in the text. [Example](../artifact/examples/packing.json) and [dual](../artifact/certificates/packed.json). |
| Proposition 3.3 | A cycle on columns and a maximum of two additive set functions certify the two optima for odd cycles | [Protocol](../experiments/PROTOCOL.md) and [independent audit](../experiments/audit.py). An additional conditional count recovers every synthetic packing bound. The restricted scalar rules are essential to the strict separation. |
| Propositions 4.1 and 4.2 | Grouped Ingleton tests and a replacement for each exceptional four-variable ray | [Cone checker](../artifact/src/small_exact.py) enumerates 41 and 35 rays. Pair symmetries cover all 32⁴ ordered tests. This statement concerns subtuples and common conditioning. |
| Theorem 4.3 | Conditional copies of the entire hidden pair and the last output given XY | The strict case at δ=1 has a short proof using m=6. It does not depend on the stronger LP optimum. |
| Theorem 5.1 and Lemma 5.2 | Random diagonal matching, a masked incidence word, coding and expurgation, then interpolation at fixed budgets | [Numerical audit](../artifact/src/check_paper.py) checks the mixture coefficients as an affine identity and the rational inequalities used to bound the loss. The analytic proof establishes the probability law and limits. |
| Proposition 5.4 and Proposition 6.3 | Extend a linear profile by the intersection of the two subspaces. Mix explicit binary components and interpolate beyond the endpoint. | The checker reads the displayed component table and computes ranks on every subset. It checks both budget lines at 0, 1 and 3/2. Affinity proves feasibility between endpoints. The extrapolation through 3/2 concerns the linear witness only. |
| Theorem 5.5 | Saturation forces a residual rank of at least two plus the deficit, and the sum over copies accounts for the remaining budget. An affine extension attains the threshold. | [Finite state proof](../artifact/src/hierarchy.py) and [LP checks](../experiments/threshold/README.md). The finite reduction uses 11 outside states. It covers all m≥2 because the slacks are affine after the reduction. The direct expansions at m=2,3,4 in check_paper.py are regression tests. |
| Section 5.5 | Affine upper certificates, and interpolation between exact LP primals | [Two triples](../artifact/certificates/copies_2.json), [three triples](../artifact/certificates/copies_3.json) and [Lean](../artifact/formal/Five.lean). The latter assumes the symmetrized extension axioms and checks integer arithmetic. A second implementation [expands dual permutations](../experiments/threshold/check.py) on labeled coordinates. |
| Theorem 6.1 | Condition on ABC, charge independent source increments, and prove a clique lower bound and a three-bag upper bound | Check the contraction identity and scaled budget arithmetic, the output clique and all bag incidences, the 164 FD-compatible blocks meeting the output, and the binary lower constructions. The template's widths are in units of log₂ N. |
| Lemma 6.2 and evaluation of Q8 | Enumerate and deduplicate the old answers before renumbering source lists. All new FD heads can be made constant in each comparison instance. | [Evaluator](../artifact/src/plan8.py), [extra stress controls](../artifact/results/probes.csv). This is worst-case optimality at fixed caps for explicit set answers. It is not a guarantee in terms of the output size of a particular input. |
| Section 7 | Controlled fixed-statistics comparisons, plus a retrospective check on archived public data | [Summary](../experiments/results/summary.json) and [direct flight bounds](../artifact/flight_baseline.csv). All time measurements are observations. The controls do not support a speedup claim for any database engine. |

## Internal review and repairs

Separate internal reviews examined the analytic core, the threshold extension, the algorithm and width calculations, and the experimental claims. A final reader reviewed the conference paper independently of its drafting. These were AI reviews within one project. A human researcher still needs to reproduce the principal arguments.

- **Budget dependence.** The impossibility claim now explicitly requires the feasible region to be described jointly linearly in budgets and optimization variables. Allowing a budget as a variable coefficient would defeat that conclusion. The inequality D ≤ 5−cδt with the additional equation t=δ illustrates why this distinction matters.
- **Limit steps.** The configuration includes the random mask. The table proof specifies the order of the limits and the contraction identity. The error terms in an almost-entropic approximation cannot be silently substituted as exact FDs.
- **Acyclicity.** The normalized model has distinct symbols. The text shows what can go wrong before chasing a repeated key. When invoking PANDA for one hidden variable we require a nonempty output and count the actual maximal legal input size. Nominal budgets are not automatically attained.
- **Transfer of copies.** For Q8 the shared set is ABCXY. Conditioning on ABC preserves the entire copy constraint over XY. No assertion is made for an arbitrary incompatible choice of copied variables.
- **Comparisons.** The bound using renumbered lists is credited to Veldhuizen's method. The algorithmic comparison is restricted to the degree-aware width bound on the original query and statistics. The exact exponent of the Q7 evaluator is not claimed to be optimal. No external fast matrix multiplication or undecidability result is required by this paper.
- **Metadata.** The final bibliography credits the Python port and the original R author separately and identifies the arXiv locator for the chase. The version-3 links in the literature note supersede the previous version-2 locators for the normal-minorant argument.

## Suggested external reading order

1. Verify the holder condition in Theorem 3.1 for a hidden head with more than one defining determinant. Check the scalar witness against repeated closure and fractional covering.
2. Read the FD-dependent copy inequality without using the numerical LP. Then check why the probability construction meets all caps after mixing, especially the KP and XY coordinates.
3. Verify both directions of the level threshold, including implicit independence in a polymatroid extension and the reduction to two distinguished triples.
4. Check the normalization of the eight-variable example, the two non-output bags, and the degree of freedom in the final C lists. Try the case where the lists are disjoint.
5. Decide whether the framing distinguishes the actual problem from prior normal-minorant, graph-width and copy results. Search for any earlier equivalent theorem without relying on the terminology used here.

Open matters include priority, the exact true exponents for positive δ, the sharp asymptotic order of the loss near zero, and transfer to other classes of evaluation algorithms. The supplied general and finite proofs do not decide them.
