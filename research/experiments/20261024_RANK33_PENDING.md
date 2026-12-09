# Rank (3,3): UNVERIFIED exploratory checkpoint

2026-10-24 20:48 UTC. No new theorem is asserted here. The 49 formal verifiers remain unchanged.

## General quantum ratio

`quantum_membership_candidate.json` stores exact expressions over Q(i)(p), the six source module rows, six target rows, candidate Groebner basis and reconstructed H. The key missing implication is target-module membership in the original module. A candidate basis and reduction of H minors by it do not prove this implication.

Run `python research/experiments/quantum_membership_input.py` from the repository root (with SymPy) after creating `work/`. It produces a 206 by 206 integer polynomial matrix with six right sides, representing a selected 103 by 103 complex subsystem. The finite-field calculation only selects a minor and is not a proof. Compile `poly_matrix_solve.c` against FLINT and GMP and feed this input to it. The ongoing solve has not completed. Even if its internal identity passes, reconstruct the polynomial coefficients and verify ALL original coefficient equations, including the omitted rows. Factor every denominator, handle all exceptional p, and only then use the membership result in a proof. A separate Singular module lift is also still running without a result.

## Two square hyperplanes

`square_h_charts.json` contains twelve proposed normal forms for invertible H under the two triangular stabilizers, with chart inequalities. Exhaustiveness including the opposite-algebra exchange still requires a written check. `square_open_chart_candidates.json` stores three restored tensors and exact low-degree Hilbert computations; none has the required polynomial-ring Hilbert series. Their coverage is not yet a theorem.

Exploration uses projective kernel charts and saturation by det(H), chart inequalities, A-pair independence, rank(T)=3, and B-pair independence. Both cubic pairs must be independent. Continuous candidates remain in the block-triangular H charts. Saturation may retain invalid boundary points; restore each tensor and check the original conditions. Singular can return exit code zero after a parse error: screen every log for ` ? ` and `Segment fault`. Rational coefficients must be parenthesized. The identifier `Top` is reserved and must not be used for a matrix.

Local ignored work files retain the 33 saturation systems and logs (`square_bothind_*`), kernel reconstructions (`rank33_square_hcharts.pkl`), and the running module solve. These local files are not claimed as portable certificates. Next: verify membership with every denominator, or classify the remaining square families using exact growth and Koszul tests. Global classification remains open; independent audits remain pending.
