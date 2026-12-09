# Rank-three biform model and generic subalgebra obstruction

Verifier92 PASS: `SYMPY_GROUND_TYPES=python .venv/bin/python code/verify_cy_rankthree_biform.py`.

- Full15-parameter cyclic kernel in the Manin-plane coordinates, with biform of bidegree(4,2).
- Exact covariance under generators of both GL2 factors; the intrinsic conic of commuting planes determines the full wedge-plane stabilizer.
- Four universal relations in the quadratic dual give the Segre product k[u,v] # k<s,t>, with six further quadratic relations. Its normal forms and dimensions are exact.
- At h_i=(-1)^i(i+1), the discriminant net quartic is geometrically smooth: a36x36 integer minor of the degree7 Jacobian matrix is nonzero modulo101, proving its characteristic-zero nonvanishing. This is a determinant certificate, not a modular Hilbert regularity inference.
- On the resulting nonempty open set, no three-generator quadratic AS3 subalgebra generated in degree1 exists. Thus the rank-two amalgamation method has a specific structural obstruction. This does not disprove rank-three AS regularity.
- Three PDFs rebuilt; paper180 pages. Page177 visually inspected; no new overfull line or undefined reference. Project/diff checks PASS. Independent audit pending; novelty unsearched.

Diagnostic computations, not regularity proofs:

- For the same integer vector h_i=(-1)^i(i+1), a GF3 bitset Gaussian quotient calculation agrees with the existing DomainMatrix method through degree6 and with the polynomial-ring Hilbert dimensions through degree24 (dimension2925 there).
- A separate GF2 sample [0,0,1,0,1,1,1,0,0,1,0,1,1,0,0] also matches through24. Characteristic2 degenerates some of the wedge geometry, so this is weaker diagnostic evidence.
- Neither modular prefix proves characteristic-zero Koszulity or regularity. The exact characteristic-zero target remains unresolved.
- The separable biform subfamily M_i=f_i*Q with f=(1,2,3,5,7), Q=diag(1,1) or diag(1,0), has exact rational Hilbert prefix(1,4,10,24,58), and hence fails already atdegree3. This is exploratory and not yet a classified boundary theorem.

Next: use the Segre quotient and biform structure to identify regularity obstructions. Search for rank-three examples with A3=20 but a later Hilbert jump, then determine the exact coefficient locus rather than infer regularity from low degrees.
