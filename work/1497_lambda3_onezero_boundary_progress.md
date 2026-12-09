# One-zero low boundary: exact progress, 2026-10-29 09:47 UTC

This is ongoing research, not a claim that the whole lambda3 classification is complete. Finite-three completed count remains 30/31. Independent mathematical audit and novelty search remain pending.

Normalize (v0,v1,v6)=(0,1,r), r nonzero. The cross rank-one atlas must use the rank-minor cover from 1486; generic row reduction must not be specialized at either rank-drop corner.

## F=r-1 nonzero

The ell=r chart away from r=-1 and the infinity chart have whole-parameter QQ unit ideals (1435). The missing (r,ell)=(-1,-1) rank-four corner is separately QQ unit (1488).

The remaining finite ell!=r rank-five chart has three curve images (1454): ell=-1 and two conics. Original/reverse lifts plus all finite exceptional algebraic number-field cases (1475,1479,1481) cover the line and conic1. The b/c generator transposition exchanges conic1 and conic2 (1467). No finite-field fractional input is used to justify these conclusions.

The line generic H4=37 was reconstructed in 1456. The conic2 exact generic H6=88 (not a numerical specialization) was reconstructed in 1491 with the native Gaussian rational-function field. All 96 coefficients were independently compared to SymPy, after the 663 independent field-operation controls of 1490. Quotient elimination checks every original relation-map and free-column identity.

1517 checks all denominators of the canonical coordinates and relation bases: they are units on the allowed parameter base (including the separately unit line u²+1 locus). At every model-defined fiber, the rank of the original degree-n relation matrix is at most its generic rank. Hence H4>=37 on the line, and H6>=88 on the conics, excluding these whole families from H=(1-t)^-4. This use of semicontinuity is an all-fiber lower bound, not an inference of Koszulity from finite Hilbert agreement.

## F=0, r=1

The ell=1 rank-five chart is QQ unit (1473). The infinity chart has four points, all excluded by exact H5=59 (1483).

For finite ell!=±1, 1504 constructs the whole QQ parameter-base ideal, with every coefficient denominator and ell²-1 inverted and physical z*PSS=1 retained. msolve QQ returns 88 basis elements, independently replayed in Singular QQ (1506). The eight FGLM equations from 1477 are necessary over this entire base, checked by reduction against the whole-base QQ ideal; the expensive rational-field lifts 1499 timed out and are not evidence.

Away from ell²+1, ell²+4ell+1, and 3ell²+4ell+3, these equations give the quadratic equation in t=z² and all coordinates. Its discriminant is
8192(ell-1)^4(ell+1)^18(ell²+1)^7(3ell²+4ell+3)^2.
Introduce w²=2(ell²+1) and parameterize ell=(u²-4u+2)/(u²-2), w=2+u(ell-1). Every finite ell!=1 point of this conic occurs: u=(w-2)/(ell-1). 1496 reconstructs all original Q/P equations and the original six relation columns, and computes exact generic H_A=[1,4,10,20,35,59,98]. 1517 confirms all coefficients and the nonzero scale are regular on this base. Rank semicontinuity excludes every such model-defined fiber.

1506 checks ell²+1 is QQ unit. For ell²+4ell+1, its four points are fully described by the QQ GB, and all have exact H5=59 (1513), via d sign and sqrt3 conjugation. For 3ell²+4ell+3, FGLM 1513 describes eight points, and all have exact H5=59 (1514), via d sign and Gal(Q(i,sqrt5)/Q). Conjugation need not fix i for a Hilbert growth obstruction. Thus these exceptional points are excluded too.

## The remaining rank-drop corner r=1, ell=-1

Recompute the cross kernel before specializing: its rank is four, not five. The free odd coordinates include v7. The v7=0 subcase is QQ unit (1489). On v7!=0 put k=v10+v13, t=v14, b=v7. The QQ GB forces k!=0 and
16bk³+(4k²+1)t=0, t²=(4k²+1)².
Thus t=±(4k²+1), b=∓(4k²+1)²/(16k³), with k(4k²+1)!=0. All other coordinates follow from the explicit substitutions in 1493/1495. The substitution of every original Q into both rational families is exactly zero, and PSS=(4k²+1)^4/(32k^5).

Both generic components have H through six [1,4,10,20,35,56,84]. At k=1 on the plus component, H agrees through degree10 (1498); this agreement alone is not a regularity proof.

A distinct exact proof now establishes that k=1 plus point is Koszul AS4: the complete primitive kernel, all 256 cyclic equations, rank6/PSS, finite dual dimensions146410 and thirteen full colon identities over QQ(i,sqrt6) pass in permanent verifier 1508. The explicit proof, fixture and certificate are integrated in all three Japanese PDFs (1509). This theorem is one point only.

1518 tries a uniform version of this filtration on T²=8k²-2. It reconstructs the four required quadratic-cover points from the generic point scheme (1510/1515); the quartic points are unnecessary because a coordinate vector can complete the full-space edge. Its first proposed open set fails a regular-coefficient check: the quadratic point normalization has poles at 32k^4-8k²+1. 1519 adds that explicit factor and is the next active attempt. No all-fiber regularity claim follows from a failed or still-running filtration attempt.

Remaining tasks: finish uniform corner regularity, handle all exceptional k and both component isomorphisms, formalize whole onezero coverage, then all-lows-zero stratum. Whole lowopen individual-fiber regularity and global classification still remain.
