# Crossing dependencies in cycles and paths

This protocol fixes a synthetic, designed experiment before running the new
benchmark. Its goals are to test whether alternating ordinary scalar bounds
can recover the one-hidden-variable optimum, to compare full and compact
formulations on the same information, and to measure the effect of witness
multiplicity on the difference between a worst-case bound and a particular
answer. It is an analytic stress test with predicted ties. No inference
about workload prevalence or engine response time is intended.

## Schemas and available statistics

For k in {3,4,5,6,7} the visible attributes are x1,...,xk, with hidden z.
The cycle inputs are z x1, x1 x2,...,x(k-1) xk and a guard
G(z,x2,...,xk) obeying the sole supplied FD z x2 ... x(k-1) -> xk. The path
control omits the z x1 input. Cycle and path describe the visible packing
constraints from the binary atoms. Each input is a distinct physical
relation with set semantics. Only its cardinality ceiling and the stated FD
may be used. There is no common key shared by all the relations. The bounds
ignore additional dependencies or marginal statistics that the materialized
data happen to satisfy.

## Fixed methods

1. Scalar cardinality baseline. Allow arbitrary finite compositions of
   taking a projection, augmenting a set by its FD closure, and applying
   fractional AGM to any already bounded sets, including derived ones.
   Log costs compose by nonnegative fractional weights. This includes
   taking the better of corresponding full-join or visible-output AGM
   bounds. It excludes conditional-entropy coordinates and inclusion-
   exclusion using lower bounds on intersections. Use an analytic expression
   for its exact optimum, with explicit derivation and matching lower
   witness checked offline. Retain the single-step projected and full-join
   fractional covers as separate comparisons.
2. Full Shannon LP with all nonempty entropy coordinates, elemental
   inequalities, the same cardinalities and the single FD.
3. Compact packing LP for one hidden variable. Record dimensions and
   verify primal and dual solutions of both LPs exactly after reconstruction.

All log costs use bits. Take the ceiling of log2 of each actual nonempty
relation size to an integer, and use precisely the same ceilings in every
method. This is exact for each single slice below. Only mixed guards can
need upward rounding. Report exact rational log bounds and real-valued
ratios 2^bound divided by the distinct answer count.

## Materialized workloads

For q in {2,4}, use both shapes at all five k and three configurations L, H,
and M, making 60 cases. Each slice generates a full row set. Each relation
is its corresponding set projection. In M, union L and H with disjoint value
ranges on every attribute, using the same tag for all attributes of a row.
All specified choices within a slice are Cartesian products.

* L. In the cycle, and also in the even path, let x1,...,x(k-1),z range
  independently over q symbols, and set xk = (z+x2+...+x(k-1)) mod q.
  In the odd path take the odd x positions independently over q^2 symbols,
  the even positions constant and z=xk.
* H. Let odd x positions below k be constants, even x positions below k
  range over q^2 symbols, and z independently over q^2. If k is odd set
  xk constant. If k is even take xk=z.
* M. Combine both slices without adding cross-slice rows. In the path the
  first binary relation x1 x2 still connects x1 to the others.

Check FD compliance, exact atom sizes, full joins and distinct outputs by
SQLite over materialized set projections. Recheck counts using the explicit
finite construction. Keep all ties, non-improvements and any differing
outcomes. L is designed to attain the compact bound. H tests how a large
guard can carry redundant hidden witnesses. M is a combination control.

## Fixed comparisons and timing

Report counts of strict gains and ties against the scalar baseline for every
shape and configuration, paired log differences in bits, and actual answer
ratios. The scalar baseline can be implemented directly for this family,
so timing it would not measure the cost of a general algorithm. Compare
only the generic LP implementations. Use the same SciPy/HiGHS backend,
one thread, one whole untimed pass, then five timed passes per model in
alternating method order. Time model construction plus optimization
separately from rational reconstruction and verification. Exclude statistic
collection, SQLite execution, artifact serialization and imports. Record
all measurements, dimensions, software versions and machine metadata.
No repeated filtering or hyperparameter selection is planned.

An offline standard-library checker will reconstruct every model and audit
stored witnesses. Replaying the SQLite materializations is a separate step
from auditing the mathematical upper bounds. Timing is observational.
