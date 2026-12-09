# Complete mixed CY wedge-rank-two classification

Verifier91 PASS: `SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_ranktwo_all_orbits.py`.

- Intrinsic symmetric lines separate the three zero/nonzero coefficient strata throughout the regular locus.
- Both nonzero: normalize w=x=1, obtaining seven arbitrary parameters modulo an explicit16-element group. Every group element and actual generator matrix is recorded. All256 products close in the group. Scalar cocycles are retained in the automorphism statement.
- Single nonzero: normalize w=1. A one-dimensional torus and mu4 give the entire action. All128 supports are retained: the torus-fixed line k/(±), and126 finite-comparison charts with at most8 candidates each. All automorphism groups are given by exact stabilizer matrices.
- Full-support extra symmetries are determined; the single-zero full-support mu4 action is free.
- Together with89 and90, existence, special values, all isomorphisms and all graded automorphisms of this entire rank-two stratum are supplied.
- Initial verifier run had a Python bracket typo before execution; corrected. Mathematical checks then PASS.
- Project and diff checks PASS. Three PDFs rebuilt, paper178 pages. Page175 visually inspected; no new overfull line or undefined reference.
- Independent mathematical audit pending; novelty unsearched. Global classification remains incomplete.

Next: rank-three wedge plane. A potentially useful equivalent representative is span(a wedge b,c wedge d,a wedge d-b wedge c), whose decomposable conic gives commuting pencils a+t*c,b+t*d. The rank-two amalgamation proof requires its specific commuting path and must not be transferred without establishing new hypotheses. Dense rank-three samples have polynomial Hilbert dimensions through7 overQQ and through12 overGF(1000003), but this is not a regularity proof.
