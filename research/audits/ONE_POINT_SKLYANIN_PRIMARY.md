# Primary-source check: one-point Sklyanin extension

Checked 2026-10-29. This is a source/hypothesis audit, not an independent audit of the new classification proof.

- Iyudu--Shkarin, *Three dimensional Sklyanin algebras and Gröbner bases*, J. Algebra 470 (2017), 378--419, [arXiv:1601.00564v2](https://arxiv.org/pdf/1601.00564), Theorem 1.1, PDF page 4. It gives Koszulity and the polynomial-Hilbert-series criterion. Applying its parameters `(1,-1,z)` satisfies the distinct-cubes condition for every `z` in characteristic zero. No elliptic-curve discriminant exclusion is added. Section 6, Corollary 6.1 independently confirms the CY criterion.
- Zhang, *Twisted graded algebras and equivalences of graded categories*, Proc. London Math. Soc. (3) 72 (1996), 281--311, [DOI](https://doi.org/10.1112/plms/s3-72.2.281), Theorem 1.1 and the definition on page 281. The proof uses only the exact module equivalence for an automorphism twist; free shifted modules are identified explicitly. The noetherian hypotheses of Theorem 5.11 are not invoked.

The original Zhang first-page text was retrieved from the scanned paper indexed by CiteSeer and checked against the publisher abstract. The Michigan PDF endpoint returned HTTP 403; no claim is made to have downloaded that endpoint. The explicit functor/free-module argument is included in the proof.

The 2026-10-29 Hesse extension applies Theorem 1.1 to `(p,q,1)`. Inside `(p+q)^3+1 != 0`, the only non-PHS cases are `(0,0)` and `(xi^j,xi^j)` for `j=0,1,2`. All nine pairs of cube roots were checked exactly to isolate these cases. The explicit twist argument applies unchanged.

Cross-check: Iyudu--Shkarin, *Potential algebras with few generators*, [arXiv:1806.06829v1](https://arxiv.org/pdf/1806.06829), Theorem 1.6, row P1, PDF page 5, gives the same two parameter generators and exclusions. The new isomorphism proof independently exhausts all projectivities of the nine Hesse inflection points; it does not infer full automorphism groups from the parameter table alone. This remains a primary-source/hypothesis check, not an independent audit.

The split-projection extension uses Artebani--Dolgachev, arXiv:math/0611590v3, Section 2, **Lemma 1**, PDF page 4. Its field is algebraically closed of characteristic different from 3; the stated projective Hesse normal form therefore applies in characteristic zero. The proof in the primary source was read, including the Fermat case.
