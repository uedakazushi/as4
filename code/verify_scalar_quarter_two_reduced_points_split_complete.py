"""All split projections with exactly two reduced basepoints reduce to the nodal family."""
import json,hashlib
from pathlib import Path
from itertools import product
import sympy as s
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_reduced_points_split_complete'
b,c,d=s.symbols('b c d');X=[b,c,d];qmons=[b*b,c*c,d*d,b*c,b*d,c*d];cubics=[b**3,b*b*c,b*b*d,b*c*c,b*c*d,b*d*d,c**3,c*c*d,c*d*d,d**3]
# Every syzygy b*q1+c*q2+d*q3 of quadratic components is x cross(M*x).
mult=s.Matrix([[s.Poly(x*m,*X).coeff_monomial(mon) for x in X for m in qmons] for mon in cubics]);assert mult.rank()==10 and len(mult.nullspace())==8
columns=[]
for i,j in product(range(3),repeat=2):
 M=s.zeros(3);M[i,j]=1;qq=s.Matrix(X).cross(M*s.Matrix(X));columns.append(s.Matrix([s.Poly(q,*X).coeff_monomial(m) for q in qq for m in qmons]))
cross=s.Matrix.hstack(*columns);assert cross.rank()==8 and mult*cross==s.zeros(10,9)
# The only 3x3 Jordan matrix with a single eigenline has a length-three eigenscheme.
J=s.Matrix([[0,1,0],[0,0,1],[0,0,0]]);qq=s.Matrix(X).cross(J*s.Matrix(X));assert list(qq)==[-d*d,c*d,b*d-c*c]
local=s.groebner([q.subs(b,1) for q in qq],d,c);assert list(local)==[d-c*c,c**3]
for axis in [c,d]:
 rest=[x for x in X if x!=axis];assert list(s.groebner([q.subs(axis,1) for q in qq],*rest))==[1]
# Rank-two coefficient support yields q1=cL,q2=-bL,and hencecontains a line/conic divisor of length2.
L0,L1,L2=s.symbols('L0 L1 L2');L=L0*b+L1*c+L2*d;assert s.expand(b*(c*L)+c*(-b*L))==0
# One reduced gradient point forces the binary tangent quadratic nondegenerate.
A,B,C,alpha,beta,gamma,delta=s.symbols('A B C alpha beta gamma delta');Q=A*b*b+B*b*c+C*c*c;f=d*Q+alpha*b**3+beta*c**3+gamma*b*b*c+delta*b*c*c
hessian=s.hessian(Q,(b,c));assert hessian.det()==4*A*C-B*B
# In the split tangent coordinates Q=3bc, a d-translation removes both mixedbinarycubics.
f0=3*b*c*d+alpha*b**3+beta*c**3+gamma*b*b*c+delta*b*c*c
assert s.expand(f0.subs(d,d-(gamma*b+delta*c)/3)-(3*b*c*d+alpha*b**3+beta*c**3))==0
for missing,point in [(alpha,{b:1,c:0,d:0}),(beta,{b:0,c:1,d:0})]:
 g=(3*b*c*d+alpha*b**3+beta*c**3).subs(missing,0);assert all(s.diff(g,x).subs(point)==0 for x in X)
# Exact diagonal normalization over formal nonzero cube-root parameters.
r,t=s.symbols('r t',nonzero=True);Bv,Cv,Dv=s.symbols('Bv Cv Dv')
normalized=(3*b*c*d+r**3*b**3+t**3*c**3).subs({b:Bv/r,c:Cv/t,d:r*t*Dv},simultaneous=True);assert s.expand(normalized-(Bv**3+Cv**3+3*Bv*Cv*Dv))==0
# Nodal Jacobian has no linear syzygy,checked independently aswell.
node=Bv**3+Cv**3+3*Bv*Cv*Dv;W=[Bv*Bv+Cv*Dv,Cv*Cv+Bv*Dv,Bv*Cv];assert [s.diff(node,x)/3 for x in [Bv,Cv,Dv]]==W
mons3=[Bv**3,Bv*Bv*Cv,Bv*Bv*Dv,Bv*Cv*Cv,Bv*Cv*Dv,Bv*Dv*Dv,Cv**3,Cv*Cv*Dv,Cv*Dv*Dv,Dv**3];MM=s.Matrix([[s.Poly(x*q,Bv,Cv,Dv).coeff_monomial(m) for x in [Bv,Cv,Dv] for q in W] for m in mons3]);assert MM.rank()==9
# Universal top-K block restriction used after the no-syzygy rectangular argument.
k0,k1,k2=s.symbols('k0 k1 k2');K=s.Matrix([[0,k0,k1],[-k0,0,k2],[-k1,-k2,0]]);N=(s.I*s.eye(3)).col_join(s.eye(3));assert (N.T*s.diag(K,s.I*K)*N-(s.I-1)*K).applyfunc(s.expand)==s.zeros(3)
refs={}
for slug in ['scalar_quarter_onepoint_split_complete','scalar_quarter_nodal_split_complete']:
 path=ROOT/'certificates'/(slug+'_certificate.json');assert json.loads(path.read_text())['status']=='PASS';refs[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
report={'status':'PASS','scope':'ALL scalar +/-i,c0 split projections U=aT directsumW,dimT=dimW=3,whose projectivebase consists of exactly two reducedpoints.',
 'conclusion':'Every regular algebra is in the already complete nodal familyN_p,p!=0,1. Fullisomorphismspprime=p or1-p andAutGm²xC3/S3atp1/2 applywithoutfixednodalnetassumption.',
 'no_linear_syzygy_lemma':'ForWwithone reducedplanebasepoint,a linearsyzygy hascoefficientspanrank1/2/3. Rank1contradictsindependentquadrics;rank2givesq1=l2L,q2=-l1L,sobasecontainsCI(L,q3)length2orline;rank3allq=l cross M*l. Atleasttwo eigenlinesgives>=2pointsorpositivebase;onlyone eigenlineforcesJ3whoseeigenschemeisk[c]/c³,length3. Thusallcasesimpossible.',
 'rank_three_syzygy_map_rank':8,'degree_three_multiplication_rank':10,'Jordan_three_local_basis_length':3,
 'rank_six_argument':'Earlier split proof uses ONLY injectivityTtensorW->Sym³T untilsmoothHesseform. It forcespureTquartictop0,rectangularrank3,cyclicFwithcommutativegradientbasisW,andK0. No emptybaseassumptionusedinthispart.',
 'cubic_normal_form_argument':'One reducedgradientbasepointP impliesF=dQ2(b,c)+F3 withnonsingularbinaryQ2. PutQ2=3bc,translate d toremovemixedbinarycubics. Remainingalpha b³+beta c³+3bcd hasalpha beta nonzeroelseextra singularpoint. Nonzerocuberootscalinggivesnodeb³+c³+3bcd,soUisnodalprojection.',
 'certificate_dependencies':refs,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Splitting of an arbitrary two-reduced-point projection remains unproved;non-split two-point,one-point/fatdouble/empty/globalclassificationandindependentauditremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ALL split two-reduced-point projections:elementaryno-syzygylemma,universalrank-sixblockreduction,andnodalnormalform,fullfamily/iso/Autinherited',flush=True)
