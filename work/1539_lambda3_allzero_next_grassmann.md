AUDIT CORRECTION 10:24UTC: All msovle GB/dimension statements below from1532v2/1533/1536/1542 are WITHDRAWN because their input saturation products were not expanded. Positive controls1552proveparsermisreadsparentheses. See1554manifest and1553correctedexpandedinputs,whichgiveSMALL11/28bases. ExactGrassmanncoordinateexpressionsbelowremainvalid. AllsharedzeroSingularQQunitremainsvalid.

# Next allzero-low reduction (not a theorem)

1527/1531 permanently certify the complete rank-drop onezero corner. All three PDFs1534 are rebuilt.

Allzero-low odd necessary variety in v2=1 has dimension4 (both QQ/GF leading ideals match), but high3 parameters are not yet imposed. QQ332-polynomial GB is57MB, GF15MB, singular-graph GF38MB; keep local only and never stage. The original inputs are retained. The allsharedzero chart (v2=v3=v7=v9=0,v10=v8/2,v5=v4/2,v4=1) is exact QQ unit in1532. S3 shared-entry orbit coverage should still be formally verified before using it as a theorem.

Next exploit the already formal Grassmann odd chart b02=1. Its source coordinate_data(D) supplies an invertible linear map M and the rank-two parametrization:
Bupper=(0,1,b0,b1,b2,b0*b2,b1*b2,b3,b4,b0*b4-b1*b3).
The auxiliary fiber variables are y0=v5,y1=v10,y2=v12,y3=v13,y4=v14.
The allzero lows are equivalent to just two equations:

y2=-4*b3+2*b4,
y4=-b0*b4+b1*b3+4*b3-2*b4.

The third low equation then vanishes identically. The resulting eight variables are b0,b1,b2,b3,b4,y0,y1,y3. In particular the highs simplify to
v11=4*b3-6*b4,
v12=-4*b3+2*b4,
v14=-b0*b4+b1*b3+4*b3-2*b4.

Odd coordinates after substitution are
v2=2*b0*b2-b1*b2-2*b1+8*b2-2*y3-16,
v3=-2*b0*b2-b1*b2+4*b1-8*b2+2*y0+2*y3+16,
v4=-4*b0*b2+4*b0+2*b1*b2-2*b1+2*y0,
v5=y0,
v7=-2*b0*b2+b1*b2+2*b1+2*y3+16,
v8=4*b0-6*b1+2*y1-16,
v9=2*b0*b2-b1*b2-4*b1+2*y1-2*y3-16,
v10=y1,v13=y3.

This parametrization automatically solves all five necessary Q's and covers all allzero-low candidates after the established S3 odd-Grassmann atlas (the even/zero cases were excluded formally1219). Reconstruct cross6x6 B on these SIX odd parameters b0,b1,b2,y0,y1,y3; detN=PSSnonzero. Factor the nine rank-three Schur numerators. They may now reduce to low-degree relations. Then add the high constraints (or all fifteen primitive bordered Pfaffians). Do not repeat the expensive unparametrized v2one GB without exploiting this structure.

An alternate route may use the polynomial-growth cubic-potential lemma already proved in TRIPLE31_EIGHTH_EXTENSION.tex (ISpotential primary classification) and the normal-extension theorem. No normality/regularity of d or domain property has been established in this allzero stratum. Degree3 identities detL=cP+linear*threeQ were explicitly tested and not found (1535). A singular-graph GF ideal has the same dimension4 as the base, but this does not prove either determinant vanishes on every component.
