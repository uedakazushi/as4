import sympy as s,sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;B,C,D,X,Y0,Z,r,u,z=s.symbols('B C D X Y0 Z r u z')
P0=[c*c,b*d,b*c+d*d];P1=[c*d,b*c+d*d,b*d+c*c]
# Necessary triangular coefficient equations for R0, with BCD nonzero.
e1=B*C-D*D;e2=Y0*C+2*D*Z;e3=B*Z-Y0*D;e4=X*D+Y0*Z
assert s.expand(C*e3+D*e2+2*Z*e1-3*B*C*Z)==0
ch={b:B*b+X*c+Y0*d,c:C*c,d:D*d+Z*c};src=[s.Poly(s.expand(q.subs(ch,simultaneous=True)),b,c,d)for q in P0]
assert src[1].coeff_monomial(b*c)-src[1].coeff_monomial(d*d)==e3
assert s.expand(src[1].coeff_monomial(c*d)-e4)==0
assert src[2].coeff_monomial(b*c)-src[2].coeff_monomial(d*d)==e1
assert s.expand(src[2].coeff_monomial(c*d)-e2)==0
Q0=s.Matrix.hstack(*map(tensor_quad,P0));Ts=s.diag(C*C,D**3/C,D*D);assert(Q0*Ts-s.Matrix.hstack(*[tensor_quad(s.expand(q.subs({b:D*D*b/C,c:C*c,d:D*d},simultaneous=True)))for q in P0])).applyfunc(s.cancel)==s.zeros(16,3)
# R1: c,d axes are fixed or exchanged. Comparing c² and d² coefficients forces X=Y0=0.
ch={b:B*b+X*c+Y0*d,c:C*c,d:D*d};src=[s.Poly(s.expand(q.subs(ch,simultaneous=True)),b,c,d)for q in P1]
assert src[1].coeff_monomial(c*c)==C*X and src[2].coeff_monomial(d*d)==D*Y0
f1=D*D-B*C;f2=C*C-B*D
assert s.expand(C*C*f1+B*C*f2-C*D*(C*D-B*B))==0
assert s.expand(C*f2+B*(C*D-B*B)-(C**3-B**3))==0
assert s.rem((B*u*u)**2-B*(B*u),u**3-1,u)==0
# Explicit S3 subgroup with b fixed, over Q(z)/(z²+z+1).
def red(e):return s.rem(s.expand(e),z*z+z+1,z)
def matred(M):return M.applyfunc(red)
R=s.diag(1,z,z*z);S=s.Matrix([[1,0,0],[0,0,1],[0,1,0]])
assert matred(R**3)==s.eye(3) and S*S==s.eye(3)and matred(S*R*S)==matred(R**2)
G=[matred(R**j*S**e)for e in range(2)for j in range(3)];assert len({tuple(M)for M in G})==6
for M in G:
 ch={b:sum(M[i,0]*v for i,v in enumerate([b,c,d])),c:sum(M[i,1]*v for i,v in enumerate([b,c,d])),d:sum(M[i,2]*v for i,v in enumerate([b,c,d]))};QQ=s.Matrix.hstack(*map(tensor_quad,P1));PP=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in P1]);rows=list(QQ.T.rref()[1]);T=matred(QQ[rows,:].inv()*PP[rows,:]);assert matred(QQ*T-PP)==s.zeros(16,3)and red(T.det())!=0
# Projective R0 line and dual-plane characters.
T=s.diag(r*r,1,r);assert T.inv().T*s.Matrix([1,1,u])==s.Matrix([1/(r*r),1,u/r]);assert r*r*T.inv().T*s.Matrix([1,1,u])==s.Matrix([1,r*r,r*u])
assert T.subs(r,-1)*s.Matrix([1,1,u])==s.Matrix([1,1,-u])
print('R0_GM2_AND_R1_GM_TIMES_S3_STABILIZERS_AND_FLAG_CHARACTERS_PASS')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full GL3 stabilizers of plane quadratic nets R0 and R1; induced square and square-free flag actions.','R0_stabilizer':'diag(D²/C,C,D), C*D nonzero; GL stabilizer Gm², projective Gm','R0_line_and_dual_plane_representatives':['(1,1,lambda), lambda modulo sign','(1,0,1)','(1,0,0)','(0,1,1)','(0,1,0)','(0,0,1)'],'R1_stabilizer':'Gm times S3, generated projectively by diag(1,zeta,zeta²) and interchange c,d','limitations':['These are stabilizers of plane nets, not automorphism groups of AS algebras.','No exclusion or classification of all lifts is inferred; independent audit pending.']}
(ROOT/'certificates/scalar_quarter_one_point_remaining_net_stabilizers_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
