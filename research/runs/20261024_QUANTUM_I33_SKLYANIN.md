# Sklyanin dual quotient, 2026-10-24

Base: e2740193b1d8e4962c9107e05bed5a4cadd91ea3, last remote push success observed 18:13 UTC.

The four-quadratic quotient B is identified exactly with a Sklyanin quadratic dual for lambda(lambda-1)(lambda+1)(lambda²-6lambda+1)!=0. The primary Smith–Stafford paper was downloaded, read and visually checked. This proves finite Koszul/Frobenius B of dimension sixteen, not yet regularity of the original A.

Exploration leading to the result: two normal quadratic expressions at lambda=2,3,-1,0, then two central expressions modulo them. The quotient at lambda=2,3 has dimensions 1,4,6,4,1,0. All four simple sign choices degenerate at lambda=-1. At lambda=2 the quotient has four square-zero lines; their basis transforms its dual into the Sklyanin commutator/anticommutator format. PBW and coordinate-filtration searches in those bases fail, as is consistent with a Sklyanin dual; no non-Koszul conclusion was drawn.

Further reusable computation: work/rank33_polynomial_elimination.py first eliminates 33 pivots constant in lambda in the original cubic relation matrix, leaving a rank-eleven polynomial residual. Three rank-eleven minors sampled at lambda=0,-1,1 have gcd one over Q(zeta8)[lambda], proving constant cubic rank 44 in all fibers. The remaining rational quotient matrix has denominators dividing 2 a³ lambda(lambda+1)². This avoids the expression-growth failure of the original generic Hilbert algorithms. The native symbolic coordinate matrix is saved in ignored work/rank33_generic_degree3.pkl. The polynomial-ring object was not picklable on the first run; saving native expressions fixed that artifact-only error.

Next: turn these computations into exact normality certificates for q1,q2 and centrality of q3,q4 modulo them; use the generic Hilbert lower bound and the finite quotient upper bound to prove a regular sequence; justify Koszul transfer from the quotient. Do not skip the transfer theorem or conflate a finite quotient with AS regularity of the original algebra.

Validation completed: all 39 exact verifiers PASS with SYMPY_GROUND_TYPES=python; make check and git diff --check PASS. Three Japanese PDFs rebuilt; new pages 66–67 and primary-source printed pages 260 and 265 visually checked. Search engines returned rate limiting / a CAPTCHA during the optional search for a Koszul lifting reference; no challenge bypass was attempted. Direct primary-source access via Numdam succeeded.
