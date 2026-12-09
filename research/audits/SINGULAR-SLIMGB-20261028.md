# Elimination audit — output-reading error corrected

## Correction, 2026-10-28 09:21 UTC

The previous audit asserted that SlimGB returned `1` for `487_9_8`. This assertion was false. The committed primary output `research/experiments/scalar_quarter_exploration/487_9_8.txt` says `SIZE 16`, `DIM 0`; the corresponding basis file contains sixteen nonconstant polynomials, ending in `g^2+2`. It does not contain the unit basis `1`. A fresh execution (`501_replay`) reproduces exactly the same basis and output. There is no demonstrated backend contradiction.

The exact point over Q(a), 8a^4+1=0, remains correct:

z4=z5=z8=0,z10=z11=-2a,z14=a,z0=4a^2,z1=-4a^3,z2=4a^3,z13=-4a^3,z16=4a^3,h=a,g=4a^2; normalized z3=z6=z7=z17=1.

All seventeen original generators **and all sixteen archived basis polynomials** vanish there. The registered independent Python verifier now checks the primary stdout, the exact basis size/nonunit distinction, and both sets of evaluations. Its historical filename is retained for traceability; it is not a counterexample to Singular. The previous claim that this example disproved an elimination output is withdrawn.

The six-triangle verifier has been rerun from the original cyclic kernel. All ten proposed necessary polynomials reduce to zero, all original ideal generators reduce to zero, and the negative control `1` remains `1`. Its twelve exact cyclotomic relation-space maps pass. The temporary fail-closed guard is removed after diagnosing the reported obstruction. This restores the six-weight classification at the level of an exact CAS-dependent proof, with independent mathematical audit still pending. It does not supply independently expanded multiplier certificates for this particular necessity step.

One additional serialization defect was corrected in the Python source: the generated Singular script now uses actual newline characters. The verifier rejects every Singular error line and requires an explicit success marker. A standard-basis control on the same six-triangle problem reached a 55-second limit; it is not counted as successful.

## Historical record

The initial audit (commits ae4e16e and5e37d02) downgraded the six-triangle result and stopped work on the basis of the mistaken unit-output assertion. Its exact proper-point calculation was valid; the interpretation of the saved output was not. Previously attempted standard-basis/homogeneous/transformation-tracking controls reached their recorded time or memory caps and established no inconsistency. No upstream software defect is claimed.

Earlier independently expanded rational multiplier proofs for four/five weights and47 nontriangle six-weight supports remain valid. The two TypeE Ore constructions and their automorphism calculations remain valid. Higher-support exploratory outputs must be classified by the full basis (`1` means unit), never by a prefix or an incomplete summary; a nonunit output is not an AS-regularity proof.
