# Finite cubic alternating descent — 2026-11-09, version 2

## Mathematical result

On `A = QQ[x,y,t,(xy)^-1]`, the original action
`T = (2 H0 H1^-1)^T` admits the five cyclic generators
`e0,e1,e3,e5,e7` (zero-based). The columns are ordered
`w0,Tw0,T^2w0,...,w4,Tw4,T^2w4`. The exact determinant is

`det K = -2500/81*x^2*y^2`.

Thus the rank-15 A-module is free of rank five over
`B = A[h]/(h^3-y*h^2+x*h-1)`, including repeated roots and `t=0`.
This is stronger than the prior single rational double-root rank witness.
The characteristic polynomial alone would not establish this freeness.

Let `E = H1 S(v)`, `W = [e0,e1,e3,e5,e7]`, and
`C_a = W^T E T^a W`. The B-valued alternating matrix is

`A(h,v) = (h^2-y*h+x) C0 + (h-y) C1 + C2`.

Set `xi = K^-1 H1^-T Q` and
`alpha_i = xi_(3i) + h*xi_(3i+1) + h^2*xi_(3i+2)`.
The five signed submaximal Pfaffians satisfy the exact identity

`signedPf(A)_i = (-8/25*x*y*h^2) * alpha_i`.

The multiplier is a unit in B and the 15 by 15 transform is invertible over A.
Consequently the coefficient ideal of these five Pfaffians is **exactly the
original Q15 ideal** on `xy != 0`, after any base change. No discriminant,
`fprime`, or `t` inversion is left in this result. The new alternating pencil
has 286 terms, counting both skew-symmetric halves; its Pfaffian coefficients
have 1,217 terms. They are regenerated, not archived as a second bulky literal.

On a double root `(h-r)^2(h-s)` with `r-s` invertible, the same ideal is given
by five Pfaffian values at r, five first derivatives at r, and five Pfaffian
values at s. The manuscript proves this using the CRT coefficient determinant
`(s-r)^2`. It also gives the corresponding second-jet formula at a triple root.
This supplies a finite rank-2/rank-0 geometric stratification for the repeated
block; it does not finish the further original-Pfaffian or AS exclusion step.

## Immutable inputs and replay

Inputs are the exact file bytes at commit
`8179b63253534d9bd80bb05e00447ebd1de2b05a`. Both were retrieved through GitHub's
base64 file API and compared byte for byte with the inputs at assessment head
`18df2e416d3d79c54fc526dec3425c5a0da4fef0`; they are identical:

- `research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_cubic_syzygy_structure_literal.json`
- `research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json`

Their complete SHA-256 values are in `certificates/finite_cubic_descent.json`.
The quadrics literal has 556,965 bytes, Git blob
`3c521c781616211bcfd251ca42b19f6a9406e7b6`, and SHA-256
`5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b`.
The syzygy literal has 104,156 bytes, Git blob
`55bc4f5982ad62350bd737d4cbe112fe4180b30f`, and SHA-256
`56d2f977325abfdfdc364ce98be0ef510bf607001da1e09bc1876a8dde327e92`.

Exact-byte identity includes trailing newlines. The incorrect quadrics hash
`ff7b287e8cb60f6afd5f615567c1e322924401a04536cc27cd98653c8a101dfd`
is exactly the hash of the pinned literal with **one extra LF byte appended**;
it is not the hash of the file at either cited commit. This identified a
provenance-metadata defect in the saved certificate, not a change to the
quadrics. The certificate's quadrics hash has been corrected. All other
certificate fields, including every mathematical result, are unchanged.
The original temporary file is not needed for replay, and no claim is made
about the process that introduced the extra byte.

Run, from any directory:

```sh
python code/verify_finite_cubic_descent.py
```

The script uses only Python's standard library, `fractions.Fraction`, a
restricted AST reader, sparse Laurent polynomials, and explicit matrix and
Pfaffian formulas. It imports no repository mathematics helper and needs no
SymPy. The saved certificate is compared exactly, including the byte hashes.
A comparison failure now identifies the differing top-level fields; it still
fails when only input identity differs. To regenerate the certificate
explicitly, add `--write-certificate` after investigating any mismatch.

The certificate includes the full B-valued pencil, the 15 by 15 change of
quadric basis, and the 15 monomial elimination pivots. It verifies:

- both pairing inverse identities, 450 entries;
- the cubic identity, 225 entries;
- alternation and self-adjointness for all 12 matrix coefficients, 2,700 entries each;
- the Krylov determinant and both inverse identities;
- both inverses of the quadric change of basis;
- all 1,170 original Pfaffian coefficient identities;
- the explicit inverse of the scalar multiplier;
- cancellation of every intermediate negative t exponent from final matrices;
- exact rational Jordan-rank diagnostics at the double-root point `(5,17/4,7)` and triple-root point `(3,3,0)`;
- rejection of a changed `Q0/v0^2` coefficient and a changed `T00` entry.

On 2026-11-09, the default replay using both exact Git input files passed every
mathematical check and the full saved-certificate comparison. The input files
were not edited. A separate replay with one extra LF appended to a temporary
quadrics copy passed the mathematical identities but was rejected for its
different input-byte identity. Thus the provenance fix does not turn a hash
mismatch into a successful verification or weaken the existing negative
controls. No original full-Pfaffian necessity certificate was replayed by this
check.

## Written proof audit of the latest generic resolution

`FIRST_I_GENERIC_GORENSTEIN_RESOLUTION.tex` correctly distinguishes a complex
from an exact resolution. Its height-three calculation, UFD argument for
`ker T = S q`, and depth argument for torsion-freeness of `coker T` provide
exactness. The tensor product and base change require the 18 cuts to be a
regular sequence on the tensor product ring; the manuscript states this
requirement rather than replacing it with linear independence. The canonical
shift, Betti self-duality and Hilbert polynomial are consistent.

This is a logical audit, conditional on the existing generic block/height
result. The earlier degree-seven Macaulay certificate has not been replayed
in this subtask. The new non-etale presentation does not prove flatness or
constant height of every fiber and cannot extend that generic Gorenstein
resolution to the discriminant-zero locus by itself.

## Scope and outstanding points

The new result is an exact finite calculation together with written algebraic
proofs. It is not a finite-field rank guess. Its use of the *original necessary
conditions* still depends on their earlier cyclic-kernel/Pfaffian derivation;
that full derivation has not been independently rerun here.

The loci xy=0 and other coefficient charts are outside this representation; their
existing claim status is unchanged. Special-fiber height/flatness/resolutions,
global L/B necessity, AS sufficiency, full exhaustion, external review and
literature priority are not established by this computation. The new
`FIRST_I_DOUBLE_ROOT_RANK_ZERO.tex` separately excludes the rank-zero stratum on
its stated xy(κ−1)(t²−4)P-invertible double-root chart.

The current Japanese manuscript is `papers/finite_cubic_pfaffian_ja.tex`.
Its introduction specifies the literal definitions of Q_i, S and H_i, the
relationship to the original rank constraint, and the existing necessity
proof that has not been replayed. Primary literature comparison with
De Negri–Sbarra and Jouve–Rodriguez-Villegas is recorded there and in
`research/literature/CURRENT_COMPARISONS.md`. The generic Frobenius/jet framework
is distinguished from the specific cyclic basis and exact unit identity.
A second reviewer read the proof and implementation and reran the same verifier;
this is internal review, not a second independently implemented verifier.

## Typesetting status

The canonical manuscript is rebuilt with LuaLaTeX by `code/build_pdfs.py`.
Current PDF hashes, page counts, resolved references and visual-review scope are
recorded in `research/audits/CURRENT_VALIDATION.md`. The draft is not submitted;
external review and an exhaustive novelty search remain open.

