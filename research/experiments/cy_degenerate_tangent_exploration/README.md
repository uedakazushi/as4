# Degenerate tangent chart exploration (253; unverified proof outline)

2026-10-26. Historical exploration outline. The full chart coverage, proof and exact identities have now been completed in verifier253 and its manuscript; those formal artifacts do not use this exploration as input. Independent audit and novelty search remain pending.

At a generic rank-three differential point with rank-two tangent quadratic restriction, aim to normalize Q=q0*q5-q1*q2-q3*q4 with q0=a²+h, q1=ab+f1, q2=ac+f2, q3=ad+f3, q4=f4, q5=bc. The cubic syzygy gives f1=b*l+d*m, f2=-c*l+d*n, f4=-c*m-b*n, with l,m,n linear and gauge(l,m,n)->(l+t*d,m-t*b,n+t*c).

Divisibility by bc yields branches m|b=0=0 or d²*n-c*d*l-c*f3=0 modulo b, and n|c=0=0 or b*d*l-b*f3+d²*m=0 modulo c. If both m∈(b),n∈(c), q4 is proportional to q5, contradicting six independent quadrics. If neither, write after gauge m=mu*b+nu*c,n=xi*b+mu*c,l=al*b+be*c with nu*xi nonzero. Then f3=al*b*d-be*c*d+mu*d²+ka*bc. A=a+mu*d+al*b-be*c and target linear changes give [A²+nu*xi*d², A*b+nu*c*d, A*c+xi*b*d, A*d,-xi*b²-nu*c²,bc]. The second relation is z0*z4+xi*z1²+nu*z2²-4*nu*xi*z3*z5=0. Script checks it exactly.

If m∈(b),n∉(c), gauge m=0. Then f3=d*l+c*t. With A=a+l, quadrics are [A(A-2l)-n*t,b*A,c(A-2l)+d*n,d*A+c*t,-b*n,bc]. They are signed 2x2 minors of rows (A,n,-c,0),(t,A-2l,d,b). The other asymmetric branch is exchanged by b/c and f1/f2.

For this matrix pencil, determinant is proportional to beta*[n_d*alpha³+(n_c-2*l_d)*alpha²*beta-(2*l_c+t_d)*alpha*beta²-t_c*beta³]. If identically zero, n_b!=0, n_d=0,n_c=2*l_d,t_d=-2*l_c,t_c=0. X=A-2*l_c*c and target changes then give b²,b*X,bc,X*d,c*X+n_b*b*d,X², i.e. line-base type L; exact linear combinations are in the log. This already has independent relation z(b²)*z(X²)-z(bX)²=0.

If the pencil has an invertible member, the minors become x wedge T*x. Six independent minors force T cyclic: otherwise two independent left eigenvectors of the same eigenvalue give a nonzero linear relation. For cyclic u, the decomposable two-vector u wedge T²u has nonzero wedge with its image under wedge²T, since u,Tu,T²u,T³u are independent. Thus the quadratic form z wedge (wedge²T)z is independent of the Plucker form z wedge z, while it vanishes on x wedge Tx. This would force a second quadratic relation and exclude CI(2,3)/CI(2,4), using the earlier image reduction and nondegenerate-chart theorem. These steps are now proved and checked in formal253; the historical tentative wording above records the discovery stage.
