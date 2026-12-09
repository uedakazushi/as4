# Complete h8=h14=0 rank-two CY layer

Verifier89 PASS: `SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_ranktwo_double_zero.py`.

- Necessity h7*h11 != 0 uses the full boundary exclusion88.
- All four shear parameters are uniquely removed, with determinant 4*h7²*h11². Scaling the two remaining coefficients gives seven arbitrary parameters.
- e=c+d, f=c-d gives a quadratic PBW presentation with exactly four overlaps. All four vanish identically over the seven-parameter polynomial ring. This establishes the entire family, including zero coefficients.
- Full isomorphisms follow from the two intrinsic decomposable lines in the wedge plane; the unique gauge leaves diagonal matrices and the flag swap. The exact scalar cocycle is retained; no universal splitting of Aut is asserted.
- All72 support orbits are enumerated. There are66 rank-two support charts, with at most16 comparison candidates; the rank-one two-coordinate chart is k* with invariant BD.
- The full-support chart A=B=1 has a Klein-four action on five nonzero parameters. Its extra stabilizer and automorphism group are explicitly checked.
- Project and diff checks PASS. Three PDFs rebuilt; paper173 pages. Page169 visually inspected. No new overfull line or undefined reference.
- Independent audit pending; novelty unsearched.

Next: h8 != 0, h14=0 (the opposite case is related by flag swap), then h8*h14 != 0. Neither case is covered by the PBW proof above. Keep both discriminants nonzero as the necessary condition proved88.
