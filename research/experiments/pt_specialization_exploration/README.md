# P/T specialization exploration (249, not registered)

2026-10-26. Formal results remain248. No claim of all-specialization Koszulity.

- `cy0_249_point_schemes.py`: exact four affine projective strata of the rank-at-most-three locus of the6x4 bilinear relation matrix, at P(lambda2,r2) and T(lambda2). The first QQ(i) FGLM attempt raised ZeroDivisionError inside Sympy; the second version uses a direct lex computation and succeeds. No numerical approximation. Closed strata obtained by setting preceding coordinates zero describe the point support, and do not by themselves count scheme multiplicities transverse to those coordinates.
- `cy0_249_Tfinite_generic.py`: fresh localized quadratic-dual computation over QQ(i)(lambda). All pivots lie in the localization at the seven recorded factors. Degree dimensions146410 and nondegenerate Frobenius pairings. This is finite-dual structure only.
- `cy0_249_Tfinite_exceptions.py`: exact finite dual checks at lambda=-2-2i and both roots of lambda²+(1-i)lambda-(2+6i)/5. All three PASS. The roots lambda=-1±i are already regular by242. Lambda=-2 has a14641 Frobenius quadratic dual but is non-Koszul and excluded by242. Thus a self-contained proof of all-lambda finite-dual structure should be possible; it would not prove all-lambda AS regularity.
- Earlier coordinate-generator Koszul filtration searches for genericT and P(lambda2,r0) leave only four principal ideals and fail to reach the full positive ideal. Do not repeat that search without changing the ideal family. Noncoordinate point lines/planes are a possible next route.

JSON files are exploratory records. Formal verifiers must regenerate their inputs.
