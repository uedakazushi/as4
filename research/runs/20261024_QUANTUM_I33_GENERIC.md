# Generic quantum-i regularity, 2026-10-24

Base: 5a668daa42cc9f0d183f0d14f97e0945fcb8c79d; remote main confirmed at 18:01:27 UTC.

A structural method replaces the stalled generic Hilbert elimination. The finite apolar family is free over Q(zeta8)[lambda] localized at zero, and its special fiber is an explicit transform of the proven T Koszul algebra. In every internal degree the finite bar complex is exact off the diagonal at zero, and generic differential ranks can only increase. This proves generic Koszulity in all degrees, then AS regularity of the quadratic dual. Every lambda transcendental over Q is covered by field extension. Algebraic parameters and infinity remain unresolved.

The new verifier checks finite flattening factorizations, minors that are units at zero, all 256 cyclic coefficients, and the exact T special-fiber transform. It does not claim that a finite number of bar computations proves generic Koszulity; that step has a written proof.

Independent audit remains pending. Full-suite and PDF checks are recorded in STATE.json after completion.

Validation: full 38-script suite PASS, including the new flat-apolar verifier. Three PDFs rebuilt and the new lemma/theorem visually inspected. An explicit page break keeps the theorem and proof together.

Further exploration, not yet a formal result: infinity has the target Hilbert dimensions through degree ten. At lambda=2,3,-1,0, two normal quadratic candidates appear, with polynomial expressions q1=2lambda YX-i lambda(lambda-1)S²+i(lambda-1)Z² and q2=(lambda+1)YS+a(lambda-1)SY+2a³ZX. Their putative automorphisms are a6*g and a7*g, g=diag(1,-1,-i,i). In the quotient by q1,q2, lambda=2 has central SZ+ZS and S²-i Z²/2, suggesting a normalizing quadratic sequence. This is not yet a regularity proof at algebraic values.
