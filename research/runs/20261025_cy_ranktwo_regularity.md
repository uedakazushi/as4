# Full mixed CY wedge-rank-two regularity

Verifier90 PASS: `SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_ranktwo_regularity.py`.

All three parameter charts are covered. Necessity is the exponential-boundary theorem88. Sufficiency uses quadratic Ore extensions over R=k[a,b,Z] with weights1,1,2, then their amalgamated free product. Z need not be central in A.

The proof explicitly supplies left/right normal forms, flat induction, and the exact sequence of induced trivial modules. The resulting weighted Tor long exact sequence computes all Tor groups of A, not just a finite Hilbert prefix. The only positive-degree nonzero map ranks from TorR are2 in bidegree(1,1) and1 in(2,2); the latter is the actual nonzero barcycle a|b-b|a. All TorA lies on the diagonal with dimensions1,4,6,4,1.

Three PDFs rebuilt; paper176 pages. Page173 visually inspected; no new overfull line or undefined reference. Project and diff checks PASS. Independent mathematical audit pending; novelty unsearched.

A narrower approach initially sought a globally central quadratic and appeared to leave an exceptional coefficient locus. The final amalgamation construction uses a commuting weighted base whose degree-two generator need not be central in A, and covers that locus as well. A searched normal-quadratic Koszul lifting theorem was not used.

Next: full orbits of the both-nonzero and single-nonzero coefficient charts. The unique shears leave diagonal transformations and, in the both-nonzero chart, the flag swap. Further normalization of the nonzero discriminant coefficients is expected to leave a finite group of order16 in the both-nonzero chart and a one-dimensional torus times mu4 in the single-nonzero chart. These next orbit formulas are not yet part of the theorem.
