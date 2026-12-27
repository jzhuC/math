# Crossing one hidden dependency

This is a controlled test of the one-hidden-variable packing. The design in
[PROTOCOL.md](PROTOCOL.md) was fixed before running the benchmark. We added
a family-specific counting argument afterwards and report it separately.
The test asks which inferences are available to a specified set of rules.
It does not measure how often such a case appears in a production workload.

## Run or verify

From this directory, the offline checks need only Python 3.10+ with SQLite.
Omit the SQLite flag to check the arithmetic without rematerializing any data.

```bash
python3 -BSO audit.py --sqlite
python3 -BSO direct_count.py
```

To regenerate everything in a separate directory, use an environment with
NumPy and SciPy as specified in the accompanying artifact. The script
looks for `compact.py` and `cones.py` under `../artifact/src`, with
`../../src` as a fallback in the source workspace.

```bash
python3 -B run.py --out rerun
python3 -BSO audit.py --sqlite --out rerun
python3 -BSO direct_count.py --out rerun
```

The driver checks a SHA-256 fingerprint of the design, materializes the
relations, compares full and projected SQL row counts against the two
finite constructions, solves the four LPs, reconstructs exact primal and
dual witnesses, and replays all checks. Timings depend on the host.
Different optimal bases can change the proof files while preserving bounds.

## What the scalar baseline can prove

Write the old edge log cap as c and the guard log cap as g. All logs are
in bits. Let J be the full join. The scalar method stores upper bounds on
the log size of projections of J. It starts with the input log caps.
It can project a bounded set, add attributes obtained by FD closure at zero
cost, and use any fractional AGM cover on already bounded sets. More
precisely, if every member of S is covered to weight at least one by
sets E with known bounds b(E), it can infer

    log |π_S J| ≤ Σ_E λ_E b(E)     for λ_E ≥ 0.

The conclusion follows by fractional cover applied to the projections.
These operations may alternate any finite number of times. One may also
apply them to a table retaining one witness per answer and then allow
the output to be a key. The lower witnesses below still apply. No rule
for conditioning on a particular tuple, storing degree sequences, or
charging an entropy increment appears in this calculus. The single-step
visible and full AGM bounds in the CSV are the usual fractional covers on
the original atoms with respective targets O and V.

A lower witness for **this method** is any nonnegative monotone set
function f, satisfying each input upper bound, invariant under FD closure,
and obeying every fractional cover inequality. Indeed each inferred cost
on S is at least f(S), by induction. A nonnegative additive function
satisfies fractional covers by adding weights coordinatewise. Their
pointwise maximum also does, by choosing a maximizer on the target.
Nonnegative linear combinations preserve all these inequalities. A block
seen by any set meeting its support is a maximum of additive functions on
individual holders, so block profiles are also valid for the cover and
projection rules.

### Odd cycle

Let k=2m+1. The FD in [the design](PROTOCOL.md) is

    z x2 ... x(k−1) → xk.

Its packing supports are the singletons x1,...,x(k−1) and the pair {z,xk}.
Consequently the k binary tables charge the edges of a k-cycle on these
supports. Half of the sum of the binary caps bounds the packing by kc/2.
Giving every block c/2 attains that value if g ≥ mc. The guard hits every
block except the first, paying mc. The general dominance result equates
this value with the full Shannon optimum. Each finite LP equality is also
certified separately in this experiment.

For mc ≤ g ≤ (m+1)c the best scalar derivation gives exactly

    ((m+1)c + g)/2.

For the upper bound cover z,x1,...,x(k−1) using half weight on each of the
guard, z x1, x1 x2, x3 x4,..., x(k−2) x(k−1). The FD adds xk. At the low
endpoint g=mc the preceding packing is a lower witness. At the high
endpoint g=(m+1)c use

    f(S) = c · max( |S ∩ {x1,x3,...,xk}|, |S ∩ {z,x2,x4,...,x(k−1)}| ).

Every binary edge meets both classes in one member. Any set containing
the determinant already sees the entire second class, so its rank stays
unchanged after adding xk. The output and full ranks both equal (m+1)c.
This witness cannot serve as a Shannon profile for c>0. Submodularity on
z x1 and x1 x2 would require 2c ≥ 3c. Interpolate the two lower witnesses
linearly in g. This proves the claimed exact formula and a gain of
(g−mc)/2 bits. All odd-cycle cases satisfy this budget range.

### Even cycles and both path controls

Cover the visible path by disjoint consecutive pairs plus an extra adjacent
edge for the last vertex when necessary. This gives ceil(k/2)c. For the
reverse, put a block of weight c on every odd visible vertex. If k is odd,
z also holds the last block. In the path there is no z x1 edge. In an even
cycle z holds nothing. Thus binary caps hold. The guard pays
(ceil(k/2)−1)c in all these cases, which the recorded guard caps permit.
Consequently the compact and scalar bounds coincide on the controls.

## Additional counting argument after the experiment

The fixed baseline deliberately limits inference to scalar projection
sizes and the stated rules. A query-specific proof with conditioning on
rows and Cauchy–Schwarz recovers the stronger odd-cycle result.

Let M=2^c and let R be the join of the internal path edges on x1,...,x(2m).
For each tuple r in R the number of possible xk values is at most

    min(d_z(r1), d_k(r(2m))),

where these are the end lists from z x1 and x(2m) xk. For each possible
z the guard FD determines at most one xk. The counts only enter this proof
and need not be collected by the estimator. Apply Cauchy–Schwarz to the
sum of minima to obtain

    |Q|² ≤ |R| Σ_{r in R} d_z(r1) d_k(r(2m)) ≤ M^m M^(m+1).

The first factor uses the matching x1 x2, x3 x4,...,x(2m−1) x(2m).
For the second factor discard these edges and keep z x1, x2 x3,...,
x(2m) xk. Their scopes partition the full attributes. This upper bound
is therefore a product of m+1 caps. Ordinary path matching suffices in
the controls. [direct_count.py](direct_count.py) verifies the matching
partitions and the arithmetic on each case. The proof justifies the
inequality for arbitrary input instances.

This extra formula matches all 60 packing bounds. The strict separation
concerns the specified scalar rules. It does not imply superiority over
all hand-derived formulas. The packing has the advantage of applying
without supplying a different counting proof for each schema.

## Results

| Shape | Cases | Strict gain over scalar rules | Ties |
|---|---:|---:|---:|
| Odd cycle, L | 6 | 0 | 6 |
| Odd cycle, H | 6 | 6 | 0 |
| Odd cycle, M | 6 | 5 | 1 |
| Even cycle | 12 | 0 | 12 |
| Path | 30 | 0 | 30 |
| Total | 60 | 11 | 49 |

The gain ranges from 1/2 to 2 bits in the eleven strict cases. The mixed
odd cycle with k=7 and q=2 has c=3 and g=9 after rounding, exactly the
low endpoint. The compact LP also improves upon the single-step visible
AGM bound in 18 cases and the full AGM bound in 53. All 60 compact values
match the complete Shannon LP. There are 28 exact finite hits including
all 20 low slices. These are designed controls. High slices can repeat many
hidden witnesses per answer. For instance at k=3 and q=4, the high cycle
has 256 full rows, 16 distinct answers, and upper bounds of 256 from the
scalar rules and 64 from the packing. The gap between an upper bound and
one actual database need not vanish even for a tight worst-case estimator.

Median milliseconds from 60 measurements per method and k on a shared
Xeon Platinum 8475B host follow. All samples use generic LP construction,
one solver thread and no cross-query cache of elemental rows. Certificate
time includes rational reconstruction and arithmetic verification within
the solver driver. The offline checker is separate.

| Visible k | Full build and solve | Compact build and solve | Full certificate | Compact certificate |
|---:|---:|---:|---:|---:|
| 3 | 1.7062 | 1.4518 | 0.7845 | 0.1531 |
| 4 | 2.3296 | 1.4736 | 2.1234 | 0.1813 |
| 5 | 4.3292 | 1.5341 | 6.2135 | 0.2294 |
| 6 | 13.7243 | 1.5699 | 16.9805 | 0.2557 |
| 7 | 74.0162 | 1.6053 | 44.9872 | 0.3081 |

The measurements exclude statistics collection, SQLite execution and
file I/O. They concern this implementation. None of the rows estimates
end-to-end speedup in a database engine.

## Files

* [instances.csv](results/instances.csv) lists all cases, actual counts,
  exact log bounds, paired differences in bits and size ratios.
* [summary.json](results/summary.json) includes group counts and timing
  aggregates. [times.csv](results/times.csv) keeps individual samples.
* [witnesses.json.gz](results/witnesses.json.gz) stores the models,
  primal and dual solutions. Attribute order is z,a,b,..., with the first
  variable occupying bit 0. The Shannon empty coordinate is omitted.
* [direct_count.csv](results/direct_count.csv) contains the additional
  post-hoc comparison. [environment.json](results/environment.json)
  records the software and CPU versions.
