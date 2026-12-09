"""Exact stabilizer and invariant coefficient action for the rank-one balanced U0."""
import json
from pathlib import Path
import sympy as s
from itertools import product
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_rankone_projection_atlas'
a,b,c,d=s.symbols('a b c d');Y=(a,b,c,d);U0=[a*b,a*d,b*b-a*a,b*c,b*d-a*c]
def mod(Q):
 P=s.Poly(s.expand(Q),*Y);return s.Matrix([P.coeff_monomial(a*a)+P.coeff_monomial(b*b),P.coeff_monomial(a*c)+P.coeff_monomial(b*d),P.coeff_monomial(c*c),P.coeff_monomial(c*d),P.coeff_monomial(d*d)])
for axis in Y:
 vs=[xx for xx in Y if xx!=axis];actual=list(s.groebner([q.subs(axis,1) for q in U0],*vs));expected=list(s.groebner([1] if axis in (a,b) else [a,b],*vs));assert actual==expected
# Full necessity from a general block preserving the base line.
A,B,C,D,E,F,G,H,L,M,N,O=s.symbols('A B C D E F G H L M N O');Ta=A*a+C*b;Tb=B*a+D*b;Tc=E*c+G*d+L*a+N*b;Td=F*c+H*d+M*a+O*b
assert mod(Ta*Tb)[0]==A*B+C*D
assert mod(Tb*Tb-Ta*Ta)[0]==B*B+D*D-A*A-C*C
mixed=[mod(Ta*Td),mod(Tb*Tc),mod(Tb*Td-Ta*Tc)]
assert [q[1] for q in mixed]==[A*F+C*H,B*E+D*G,B*F+D*H-A*E-C*G]
assert [q[0] for q in mixed]==[A*M+C*O,B*L+D*N,B*M+D*O-A*L-C*N]
# Thus T^tT=rho I,T^tV=mu0 I,T^tL=eta0 I; invertibility gives rho*mu0!=0.
mu,eta,x,y,u,v,w=s.symbols('mu eta x y u v w');rho=A*A+B*B
records=[]
for sign in [1,-1]:
 aa=A*a-sign*B*b;bb=B*a+sign*A*b;cc=mu*(A*c-sign*B*d)+eta*aa;dd=mu*(B*c+sign*A*d)+eta*bb
 matrix=s.Matrix([[s.Poly(image,*Y).coeff_monomial(var) for image in [aa,bb,cc,dd]] for var in Y]);assert s.factor(matrix.det())==mu*mu*rho*rho
 sub={a:aa,b:bb,c:cc,d:dd};assert all(mod(Q.subs(sub,simultaneous=True))==s.zeros(5,1) for Q in U0)
 Q=x*a*a+y*a*c+u*c*c+v*c*d+w*d*d;image=mod(Q.subs(sub,simultaneous=True))
 assert s.expand(image[0]-rho*(x+eta*y+eta*eta*(u+w)))==0
 assert s.expand(image[1]-rho*mu*(y+2*eta*(u+w)))==0
 assert s.expand(image[2]+image[4]-rho*mu*mu*(u+w))==0
 disc=s.expand(image[3]**2-4*image[2]*image[4]);assert s.expand(disc-rho*rho*mu**4*(v*v-4*u*w))==0
 records.append({'orientation':sign,'binary_trace_scale':'rho*mu²','binary_discriminant_scale':'rho²*mu⁴'})
# On trace-zero q, nondegenerate symmetric binary form has eigenvalues+/-nonzero.
# The accompanying elementary orthogonal diagonalization is given in the proof.
assert s.expand((s.Matrix([[u,v/2],[v/2,-u]])**2)[0,0]-(u*u+v*v/4))==0
traceless=mod((x*a*a+y*a*c+c*d).subs({c:c+eta*a,d:d+eta*b},simultaneous=True));assert traceless==s.Matrix([x+eta*y,y,0,1,0])
# y!=0: shear eta=-x/y killsx, then (c,d)->mu(c,d) and rescaleq bymu^-2
# sends residualy to y/mu, so mu=y givescd+ac. y0/x!=0: choosemu²=x.
assert s.cancel((x+eta*y).subs(eta,-x/y))==0
assert s.cancel((y/mu).subs(mu,y)-1)==0
# The general nonzero trace completing square is also an original coefficient identity.
assert s.cancel((x+eta*y+eta*eta*(u+w)).subs(eta,-y/(2*(u+w)))-(x-y*y/(4*(u+w))))==0
report={'status':'PASS','scope':'Complete GL4 stabilizer and quotient coefficient action for U0=<ab,ad,b²-a²,bc,bd-ac>;fulltracelessqcover. ThisisNOTyetall6Kroneckermodelcoverage.',
 'base_scheme':'Exactly the reduced line a=b=0,all4affinecharts verified.',
 'general_extra_quadric':'q=x a²+y ac+u c²+v cd+w d² moduloU0;two reduced points iff v²-4uw!=0.',
 'full_stabilizer':'(a′,b′)=(a,b)T,(c′,d′)=mu*(c,d)T+eta*(a,b)T,T inGO2,mu!=0,eta arbitrary;T=[[A,B],[-sign B,sign A]],sign±1,rho=A²+B²!=0.',
 'coefficient_action':'x′=rho*(x+eta*y+eta²(u+w)),y′=rho*mu*(y+2eta(u+w)),binarytrace′=rho*mu²*(u+w),binarydisc′=rho²*mu⁴*(v²-4uw).',
 'traceless_complete_orbit_cover':['cd','cd+a²','cd+ac'],
 'traceless_normalization_argument':'Nondegenerate traceless symmetric binary matrix hasdistinct eigenvalues+/-s;orthogonal diagonalization,thenorthogonal pi/4rotation givescd. Residualq=cd+x a²+y ac;ifyunit shearkillsx andmu=y normalizesy;ify0/xunit square-rootmu normalizesx;elsecd.',
 'traceful_status':'Completing-square identity verified,butfullspectralorbitatlas andASclassificationnotclaimedhere.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Tracefulqfamilies,otherKroneckerembeddings/rankdroppencils,globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS FULL_U0_STABILIZER_AND_ALL_TRACEZERO_Q_COVER',flush=True)
