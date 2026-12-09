"""Exact all-coefficient exclusion of the R0 square direction c."""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic,INDEX,WORDS
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_ramified_net_c_square_flag_excluded'
a,b,c,d=Y;u,v,z,w,x,y=s.symbols('u v z w x y')
def ordered_det(B,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(B).convert_to(dom).to_list();fac=dom.one;n=len(mat)
 while n and mat[0][0]and mat[0][0].is_ground:
  p=mat[0][0];fac*=p;inv=dom.exquo(dom.one,p);top=mat[0];mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 if n<=4:
  from itertools import permutations
  val=dom.zero
  for perm in permutations(range(n)):
   term=dom.one
   for i,j in enumerate(perm):term*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*term
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)

def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(ch,simultaneous=True)))for f in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.factor(T.det())!=0;return s.factor(T.det())
U=[a*a,a*c,c*c+u*a*b+v*a*d,b*d,b*c+d*d+z*a*d]
full=[a*a,a*c,c*c+u*a*b+v*a*d,b*d+w*a*b+x*a*d,b*c+d*d+y*a*b+z*a*d]
assert space(full,[a*a,a*c,c*c+u*a*b+v*a*d,b*d,b*c+d*d+(z-2*w)*a*d],{b:b-x*a,c:c-y*a,d:d-w*a})==1
rec=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert len(rec['U'])==5 and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U))
ij=list(combinations(range(11),2));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);N=s.Matrix(rec['N']);assert N.shape==(3,55) and (M*N.T).applyfunc(s.expand)==s.zeros(256,3)
assert N[:,rec['kernel_pivot']].det()==-2
phaseinv=[s.Integer(1)]*5+[s.I]*6;Mp=M*s.diag(*[phaseinv[j]*phaseinv[l]for j,l in ij]);bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));R=((Mp+bar)/2).applyfunc(s.expand);perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];assert (Mp-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,55)
rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==52 and ordered_det(R[rows,cols],[u,v,z])==s.Rational(1,32768)
A=s.zeros(11);coeff=s.symbols('z0:3')
for val,(j,l)in zip(N.T*s.Matrix(coeff),ij):A[j,l]=val;A[l,j]=-val
D=s.diag(*([1]*5+[-s.I]*6));C=(D*A*D).applyfunc(s.expand);assert C==s.Matrix(rec['C'])
def pf4(ix):
 j,l,m,n=ix;return s.expand(C[j,l]*C[m,n]-C[j,m]*C[l,n]+C[j,n]*C[l,m])
rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)]
H=[s.expand(sum(rad[j]*C[j,5+l]for j in range(5)))for l in range(6)];assert H==[0]*6
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,R0=<c²,bd,bc+d²>,U cap aV=<a²,ac>.','coefficient_parameters':['u','v','z'],'kernel_dimension':3,'kernel_minor':'-2','constraint_minor':'1/32768','all_H_zero':True,'conclusion':'Every lift coefficient and all specializations of this square flag are excluded.','limitations':['Other R0 flags and all R1 lifts remain; global classification incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: R0 c square flag excluded for all three coefficients')
