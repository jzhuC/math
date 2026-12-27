# Verification points for the conditional-copy threshold

Use m=2,3, and for each use the predicted crossover x=1/(m+1).
The four fixed points are x−1/24, x, x+1/24, and 1. The first three test a
small rational interval straddling the threshold. The endpoint at 1
connects to the separate finite certificates for the integer-cap example.

Use all four FDs and all nine input caps, including the four physical guards.
The sole varying log budget is on KP and equals 5−delta. Coordinates are
ordered X,Y followed by m independent labels H_i,K_i,P_i. The copy
constraint is conditional independence over XY in the polymatroid LP.
The solver may use the permutation symmetries and FD closures. Audit the
primal vectors in all labeled coordinates and lift each dual by averaging
over all permutations of the triples and exchange of X,Y. The auditor
must not use the solver's coordinate reduction or any numerical package.
LP values bound true entropy from above. A matching primal gives
attainability only in the specified relaxation.
