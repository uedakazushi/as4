# 2026-10-28 05:18 UTC — execution-environment outage recovery

## Stop reason and durable checkpoint

At approximately 05:18 UTC the managed execution environment became unavailable.
Both an exec-server transport failure and "No usable execution environment is available"
were observed. The environment context explicitly reported unavailable.
This is an execution blocker, not a mathematical classification result.
Its cause is unknown. Do not infer an OOM diagnosis.

The last fully built and verified mathematical checkpoint was pushed and remotely
verified at 05:09:02 UTC:

- main: 04da4f842d3bf1a57fe3cc946b1fe86e469ee0c9.
- All three Japanese PDFs at that checkpoint were BUILT.
- New verifiers 434/442/444/452 passed individually; make check and diff check passed.
- Entire scalar-quarter c1 classification is in the earlier f8ea01a checkpoint.
- c0 with four independent base points and at most three repeated multidegrees is classified.
- The matching PBW family H_alpha, all its parameter isomorphisms and full graded
  automorphisms are also proved at this checkpoint.
- Final AS4 classification, independent audit and novelty remain unfinished.
- Completion of the historical full verification suite remains unconfirmed.

After this checkpoint the work described below was performed. Its console PASS
was observed, but its new primary files were not committed before the outage.
This recovery note preserves the mathematical proofs and reconstruction instructions.
Do not pretend that the missing primary certificate or the last PDF build has
already been checked in a fresh checkout.

The last PDF build, work/458_pdf.log, had reported plan and notes BUILT; completion
of the paper and of the whole build was not observed before the outage.

## Immediate continuation

1. Read this note before following the older next_action in STATE.
2. If /workspace/as4 survived, preserve its uncommitted 458/459 files and inspect them.
   Do not overwrite work or reset the checkout.
3. Fetch/reconcile the remote main recovery commits without force or a new branch.
   If the local four-weight claim/state edits exist, retain them and regenerate their evidence.
4. If the workspace was lost, reconstruct the 458 proof/certificates from the
   already pushed 455 sources and logs, as explained below.
5. Re-run the new four-weight verifier, make check, and all three PDF builds.
6. Continue five-or-more repeated-weight supports and the other c0 base geometries.
   Nothing here establishes the final classification.

For the next run avoid a large CAS computation concurrently with LuaLaTeX.
At the outage a bounded full-support Singular computation and a PDF build were
running together. This is context for resource management, not a diagnosis.

## Result 458: complete classification for at most four repeated multidegrees

Scope: scalar Nakayama +/-i, c=0, four independent commutative base points,
top with at most four repeated-letter multidegrees.

Conclusion: scalar quantum family; B_m; H_alpha. The exceptional derivation
algebra D is H_alpha at x=0, so it is already included.
All parameter identifications and full graded automorphism groups are those
proved in the committed matching-family/quantum/opposite-pair files.

There are 495 supports of size four, in 27 S4 orbits:
20 have weight rank four and all four nonzero coefficients can be normalized to 1.
Seven have weight rank three; normalize the first three coefficients to 1 and
the last to l != 0. All triples of distinct repeated weights are independent.

The exact global-parameter proof uses polynomial rings with h*p-1 and, for
the rank-three cases, g*l-1. Consequently it does not omit exceptional nonzero l.
Do not replace this by an unsupported assertion about a generic rational-function field.

The 27 global witnesses are ALREADY DURABLE in the 04da4f8 commit:

    research/experiments/scalar_quarter_exploration/455_CASE_generators.json
    research/experiments/scalar_quarter_exploration/455_CASE.txt
    research/experiments/scalar_quarter_exploration/455_CASE.sing

Here CASE runs from 0 through 26. Their generation script is:

    research/experiments/scalar_quarter_exploration/cy0_455_four_weight_witnesses.py

The 455_25.txt blob was independently fetched through GitHub after the outage:
blob 4288455d41498b1d430210f82d088be61f271ecd, length 119030 bytes.
Thus this is not a presumed local-only archive.

Each .txt log prints COEFF row column followed by the exact polynomial coefficient.
Parsing these into a matrix L gives targets[j] = sum(generators[k]*L[k,j]).
The published generator JSON supplies the exact ring generators and targets.
All generators must be independently reconstructed from the complete cyclic kernel,
not merely trusted from a witness.

Of the 27 orbits, 25 have target 1 and are empty on the full p,l-open set.
Two remain:

### Case 0: full all-boundary cubic growth obstruction

Repeated coefficients z0=z1=z2=1, z3=l != 0; others zero.
The global witness gives

    Delta = z11^2 + 4*z14^2 = 0.

On the two roots z11=-2*eps*z14, eps=+i or -i, two further global ideal-membership
calculations give

    z8 + 2*eps*z10 = 0,
    z5 - eps*z10 + eps*z14 = 0,
    z4 + 2*z10 + 2*z14 = 0.

The branch calculations were completed and used by the passing verifier, but their
456 files were NOT in the last mathematical commit. Reconstruct them from the
published 455_0_generators.json: substitute z11=-2*eps*z14 in every generator,
use the three targets just displayed, and work over Q(i) in variables
z4,z5,z8,z10,z14,h,l,g with minpoly i^2+1.
Singular std/reduce and lift completed immediately for both branches.

Set t=z10, w=z14. Thus

    z11=-2*eps*w, z8=-2*eps*t, z5=eps*(t-w), z4=-2*(t+w),
    p = 8*t*w*(t+w) != 0.

The entire parameter domain t*w*(t+w)*l != 0 is irreducible on each branch.

Construct the real relation graph from

    Theta = i*C_KS*C_SS^(-1),
    r_j = S_j + sum_k Theta[k,j] K_k.

S_j=(x_ax_b+x_bx_a)/2, K_j=x_ax_b-x_bx_a,
edge order 01,02,03,12,13,23, variables a,b,c,d.

For eps=+i, columns 0,1,2 contain precisely

    ba,
    ac + delta*(ab-ba),
    ad + eta*(ab-ba),

where delta=Theta[0,1], eta=Theta[0,2].
Consequently R contains ba, a(c+delta*b), a(d+eta*b).
There are two pure cubic intersection vectors

    b tensor a tensor (c+delta*b),
    b tensor a tensor (d+eta*b).

For eps=-i the reversed vectors are

    (c-delta*b) tensor a tensor b,
    (d-eta*b) tensor a tensor b.

The four first-letter contractions of the top w also lie in
(R tensor V) intersect (V tensor R).
Take these four columns first, then the two pure cubic columns.

EXACT SIX-BY-SIX MINORS (zero-based row numbering, ordinary 64-word order):

- eps=+i: rows [4,6,17,18,19,36], columns [0,1,2,3,4,5],
  determinant = -i*(l*w+t)/(4*t).
- eps=-i: rows [4,6,7,17,18,33], same columns,
  determinant = -i*(l*w+t)/(4*w).

These identities were recomputed from the cyclic kernel and real relation graph.
They establish six independent intersection vectors over Q(i)(t,w,l).

IMPORTANT BOUNDARY ARGUMENT:
M=[R tensor V | V tensor R] is 64x48 and is regular on the entire p-open domain.
The six intersection vectors imply rank M <= 24+24-6 = 42 on a dense open set.
Every 43-minor therefore vanishes identically as a rational function.
Because the parameter domain is irreducible and the denominators of M are nonzero
there, those minors vanish at EVERY point with p != 0, including l*w+t=0.
Thus dim A3 = 64-rank M >= 22 everywhere, contradicting the required value 20.
This is a determinantal rank bound, NOT a claim that AS regularity is preserved
under degeneration.

This shorter argument replaced a very long symbolic nullspace computation
work/cy0_454_four_zero_syzygies.py. Its own Python process was stopped deliberately
after the exact minor proof succeeded. Do not treat the incomplete 454 calculation
as a completed certificate or as a remaining mathematical blocker.

### Case 25: matching family is exhaustive

Repeated coefficients z0=z3=z9=1, z17=l != 0.
The six globally verified ideal targets are

    z14, z8, z4, 4*z5-z11, 4*z10-z11, z11^2-8*(l+1).

Put u=z11. Then z4=z8=z14=0, z5=z10=u/4,
u^2=8*(l+1) and p=u*(l-1) != 0.
Hence u!=0 and l!=+1,-1; no special values have been omitted.
Set alpha=2*(1+i)/u. Then l=i/alpha^2-1.
The actual relation graph is exactly H_alpha from the committed matching-family proof.
Here l!=0 means alpha^2!=i, i.e. the genuinely four-weight part.
The l=0 exceptional D class is already present in the complete three-weight classification.

Combining the two cases, the 25 unit ideals, and the committed <=3 classification
proves the stated <=4 classification. It says NOTHING yet about five or more
repeated weights or other base geometries.

### Exact verification actually observed before the outage

At about 05:14:55 UTC the new verifier printed:

    ALL_GLOBAL_PARAMETER_IDEAL_IDENTITIES_PASS
    DENSE_OPEN_SIX_CUBIC_VECTORS_PASS 1
    DENSE_OPEN_SIX_CUBIC_VECTORS_PASS -1
    PASS: all495 four-weight supports,29 global parameter witnesses,all-boundary growth obstruction;at-most-four classification

Local primary files created after the last mathematical commit:

    code/verify_scalar_quarter_zero_commutator_four_weights.py
    certificates/scalar_quarter_zero_commutator_four_weights_certificate.json
    research_inputs/scalar_quarter_zero_commutator_four_weights_witness.json
    research_inputs/scalar_quarter_zero_commutator_four_weights_minor_1.json
    research_inputs/scalar_quarter_zero_commutator_four_weights_minor_-1.json
    research/proofs/SCALAR_QUARTER_ZERO_COMMUTATOR_FOUR_WEIGHTS.tex

Also modified were CLAIMS, the checker verifier list, and the three TeX source
documents. The proof was integrated and the 458 PDF build was started.
If the workspace is gone, recreate these before claiming a fresh reproducible PASS.

Regeneration outline for the verifier:

1. Rebuild C, p and E from the committed 18-dimensional cyclic-kernel certificate.
   Use the same physical (S6,iK6) frame and Pfaffian adjugate conventions as 444.
2. Parse the 27 archived 455 logs and JSON files, then regenerate the two 456
   branch records. This yields 29 records.
3. In a Q(i) polynomial ring with z4,z5,z8,z10,z11,z14,h,l,g, independently
   reconstruct every generator from E. Strip a variable monomial factor only
   when that variable is a factor of p; add h*p-1 and, if rank3, g*l-1.
4. Expand every exact generators*lift identity and check the expected targets.
5. Rebuild the two case0 real graphs; check that columns 0..4 have only their
   stated diagonal K entries and possible K01 components.
6. Construct F=Z*C*Z^T and its four first-letter 64-entry slices. Append the
   two pure cubics and recompute the two exact minors recorded above.
7. Enumerate all 495 supports, check 27 disjoint orbits, weight ranks 20+7,
   and all three-weight normalizations. The other conclusions are structural
   proofs, not a finite-field inference.
8. Check the committed three_weights and matching_family dependency certificates.
9. Rebuild all three PDFs and check scope/claim status independently.

All new claims remain proof_written, audit pending, novelty unsearched.

## Structural result 460: finite nonempty base length <=4 for c0

This proof was written locally in:

    research/proofs/QUADRICS_FINITE_LENGTH_GENERAL_BOUND.tex

It was not yet linked into the three TeX documents.
The claim was recorded locally with computation_status=not_applicable because
the argument is structural and does not require a numerical test.

General statement:
For a d-dimensional space U of quadrics in four variables, d>=4, if its
projective base scheme Z is finite and nonempty, length Z <= 10-d.
No reducedness or Cohen--Macaulay assumption on S/(U) is made.

Proof:
Height(U)=3, so choose a regular sequence q1,q2,q3 in U and extend it to a basis
q1,...,qd. Set B=S/(q1,q2,q3). This is a one-dimensional quadratic complete
intersection of projective length 8.
Choose a linear form ell nonzero at every point of this complete intersection.
It is regular on B. Dehomogenize A=B/(ell-1), a length-8 algebra.
The degree filtration has dimensions (1,4,7,8), with associated graded algebra
B/(ell), an Artin quadratic CI with Hilbert series (1+t)^3.

Any nonzero linear functional lambda annihilating F2 A has a nondegenerate
multiplication pairing. Indeed, for an element of filtration degree j use the
perfect degree j versus 3-j pairing in the associated graded CI.
Therefore no nonzero ideal of A is contained in ker(lambda)=F2 A.

The images of q4,...,qd are independent in F2 A, since dehomogenization
B2 -> A is injective (ell is regular). Their generated ideal J is nonzero.
It contains their (d-3)-dimensional span in F2 A, and must contain a further
independent element outside F2 A. Thus dim J >= d-2.
All of Z lies in ell!=0 and its coordinate algebra is A/J, so

    length Z = dim A/J <= 8-(d-2) = 10-d.

For c0, dim U=6, giving length Z<=4.
This extends the committed FIVE_QUADRICS_FINITE_LENGTH_BOUND argument.
Empty bases and positive-dimensional bases are not covered.

## Frontier after recovery

A new exploratory script work/cy0_459_higher_supports.py enumerated all higher
supports. Their S4-orbit counts are:

    size5:38, size6:48, size7:38, size8:27,
    size9:13, size10:5, size11:1, size12:1.

There is one rank3 weight support at size5 and one at size6; all remaining
higher support weight matrices have rank4.
Choose independent weight rows, normalize those nonzero coefficients to 1,
keep every remaining coefficient as a nonzero parameter, and add an inverse
of their product together with the inverse Pfaffian.
The full-support case was attempted with a 90-second time and 1.8-GB per-process
virtual-memory limit, while a PDF build was also running. Its last observed log
was only "START 459_12_0": NO RESULT WAS OBTAINED.
The planned size5 batch likewise has no observed result before the outage.
Do not report it as a unit ideal, a PASS, or a completed classification.

Earlier full18-variable attempts are already documented:
one timed out, another hit its 3-GB process limit. These are failed approaches,
not proofs of a mathematical impossibility.

Beyond higher supports:
finite nonempty c0 bases have length <=4 by the new lemma.
Four collinear points, or three collinear points, force an entire line of
quadrics' base points and cannot be finite. Four coplanar points with no three
collinear lead to U=ell*V plus two plane conics (dim6).
This observation was only a suggested next reduction, not a classification.
Empty, positive-dimensional and nonreduced c0 bases still need full treatment.

## Runtime and Git commands

Use the existing credential helper for the push command only:

    git -c 'credential.helper=!gh auth git-credential' push origin main

No credential, permission, network policy or global configuration changes were made.
Only main, no branches, PRs, force pushes or Actions.

In a restored workspace:

    source /workspace/as4-tools/activate.sh
    make check
    make pdf

Singular lives under /workspace/as4-cas/root/usr/bin/Singular when that workspace
survives. Its process modules require the session environment variable

    SINGULAR_PROCS_DIR=/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD
    LD_LIBRARY_PATH=/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu

Keep old certificates/cy_* elapsed_seconds-only changes out of staging.
Do not claim the unobserved historical full-suite run finished.
