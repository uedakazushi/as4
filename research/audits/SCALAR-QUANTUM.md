# SCALAR-QUANTUM — proof written, independent audit pending

The result is restricted to quantum polynomial algebras. It does not recognize every scalar-Nakayama target as quantum. Gaddis, Theorem2.4, and Jin, Theorem4.5, were checked in primary full text; the general isomorphism and automorphism principles are known.

A self-contained normal-linear-element proof uses Newton polytope multiplication inside the quantum polynomial domain. No domain hypothesis is added to the global target. Maximal linear components of the set of normal degree-one elements are the equal-row blocks. Their dimensions and cross commutation parameters give all isomorphisms and automorphisms.

Conventions: row product rho means Nakayama rho^(-1), not rho. Verifier80 checks the signed cyclic identity directly. The full six equal-row loci and all24 parameter permutations are retained. Large block actions are checked symbolically; finite examples supplement the written exhaustive partition analysis.

The first verifier run exposed Python integer division producing floats in specialized parameter matrices; all inputs are now sympified before division, and the full corrected exact verifier passes. No floating computation is evidence.

Clifford overlap is coordinate independent because Sym^2(V) is GL(V)-stable. All relations are symmetric precisely when every q_ij=-1.
