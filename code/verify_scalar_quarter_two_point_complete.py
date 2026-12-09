"""Complete finite two-support scalar-quarter c1 classification via the all-plane-four exclusion."""
import json,math
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text())
a,b,c,d=Y;lam=s.symbols('lam');r=s.symbols('r:5');h,A,D,X,Y0=s.symbols('h A D X Y0')
av=s.Matrix(r[:4]);dv=s.Matrix(r[1:]);Ma=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0]]);Md=s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1]])
P=s.Matrix([[1,-3*h,3*h*h,-h**3],[0,1,-2*h,h*h],[0,0,1,-h],[0,0,0,1]])
rp=[r[0]+4*h*r[1]+6*h*h*r[2]+4*h**3*r[3]+h**4*r[4],r[1]+3*h*r[2]+3*h*h*r[3]+h**3*r[4],r[2]+2*h*r[3]+h*h*r[4],r[3]+h*r[4],r[4]]
assert(P.inv()*(av+h*dv)-s.Matrix(rp[:4])).applyfunc(s.expand)==s.zeros(4,1)
assert(P.inv()*dv-s.Matrix(rp[1:])).applyfunc(s.expand)==s.zeros(4,1)
def quartic(rr):return sum(s.binomial(4,j)*rr[j]*X**(4-j)*Y0**j for j in range(5))
assert s.expand(quartic(rp)-quartic(r).subs(Y0,Y0+h*X))==0
Pdiag=s.diag(D**3,A*D**2,A*A*D,A**3);rpdiag=[A**(4-j)*D**j*r[j]/(A**3*D**3)for j in range(5)]
assert(Pdiag.inv()*(A*av)-s.Matrix(rpdiag[:4])).applyfunc(s.cancel)==s.zeros(4,1)
assert(Pdiag.inv()*(D*dv)-s.Matrix(rpdiag[1:])).applyfunc(s.cancel)==s.zeros(4,1)
reverse=s.zeros(4)
for j in range(4):reverse[j,3-j]=-1
assert reverse.inv()*dv==s.Matrix([-v for v in r[::-1][:4]])and reverse.inv()*av==s.Matrix([-v for v in r[::-1][1:]])
# These elementary invertible changes generate GL2, with the standard binary-quartic action up to a harmless scalar.
models=[('hankel_chart',[a*b-c*d,a*d-lam*a*b,a*a-b*d-lam*a*c,d*d-lam*b*d-a*c],[b*b,b*c,c*c,a*b,a*c,b*d],[1,0,lam,0,1],[1,2],4096),('triple',[a*c,d*d,a*a-b*d,a*b-c*d],[b*b,b*c,c*c,a*a,a*b,a*d],[0,1,0,0,0],[2,3],512),('double_simple',[a*c,a*d-b*d,a*b-c*d,a*a-a*b-d*d],[b*b,b*c,c*c,a*b,a*d,d*d],[1,0,1,0,0],[2,3],4096)]
def primitive(p):
 if not p:return p
 num=0;den=1
 for co in p.coeffs():num=math.gcd(num,int(co.numerator));den=math.lcm(den,int(co.denominator))
 return p*fmpq(den,num)
def det(B):return DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(s.QQ_I.poly_ring(lam)).det().as_expr()
def wedge(u,v):return s.kronecker_product(u,v)-s.kronecker_product(v,u)
for name,U0,Q,rr,complement,kdet in models:
 rec=proof[name];assert all(s.expand(s.sympify(e)-q)==0 for e,q in zip(rec['U0'],U0))and list(map(s.sympify,rec['Q']))==Q
 aa=s.Matrix(rr[:4]);dd=s.Matrix(rr[1:]);ee=s.eye(4);P=s.Matrix.hstack(aa,ee[:,complement[0]],ee[:,complement[1]],dd);assert P.det()!=0
 images=s.Matrix.hstack(Ma*aa,Ma*P[:,1],Ma*P[:,2],Ma*dd,Md*P[:,1],Md*P[:,2],Md*dd);sv=[a*a,a*b,a*c,a*d,b*d,c*d,d*d]
 assert all(images*s.Matrix([s.Poly(q,*Y).coeff_monomial(m)for m in sv])==s.zeros(3,1)for q in U0)
 basis=s.Matrix.hstack(*map(tensor_quad,U0+Q));bd=det(basis[[0,1,2,3,5,6,7,10,11,15],:]);assert bd!=0 and not bd.free_symbols
 Z=list(map(tensor_quad,U0));QQ=list(map(tensor_quad,Q));B=s.Matrix.hstack(*[wedge(Z[j],Z[k])for j,k in combinations(range(4),2)],*[wedge(q,k)for q in Z for k in K],*[wedge(K[j],K[k])for j,k in combinations(range(6),2)],*[wedge(q,K[2])for q in QQ]);M=s.Matrix.hstack(*[cyclic(B[:,j],s.I)for j in range(51)]);N=s.Matrix(rec['N']);assert N.shape==(6,51)and(M*N.T).applyfunc(s.expand)==s.zeros(256,6);assert s.expand(N[:,rec['kernel_pivot']].det()-kdet)==0
 assert len(rec['constraint_rows'])==len(rec['constraint_cols'])==45
 expected=-128*s.I*(lam-1)*(lam+1)if name=='hankel_chart'else 256*s.I if name=='triple'else-128-128*s.I
 assert s.expand(det(M[rec['constraint_rows'],rec['constraint_cols']])-expected)==0
 if name=='hankel_chart':
  for key,val in [('lambda1_rank',1),('lambda_minus1_rank',-1)]:
   rank=proof[key];assert len(rank['constraint_rows'])==len(rank['constraint_cols'])==45
   assert det(M.subs(lam,val)[rank['constraint_rows'],rank['constraint_cols']])==128
 # The same polynomial kernel stays independent at both exceptional parameter values.
 z=s.symbols('z:6');vv=N.T*s.Matrix(z);assert vv[45:48]==[4*z[0],4*z[1],4*z[2]]
 T=s.zeros(11)
 for val,(j,k)in zip(vv[:6],combinations(range(4),2)):T[j,k]=val;T[k,j]=-val
 for j in range(4):
  for k in range(6):T[j,5+k]=vv[6+6*j+k];T[5+k,j]=-T[j,5+k]
 for val,(j,k)in zip(vv[30:45],combinations(range(6),2)):T[5+j,5+k]=val;T[5+k,5+j]=-val
 T[4,7]=1;T[7,4]=-1;phase=s.diag(*([1]*5+[-s.I]*6));C=(s.I*phase*T*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']);ctx=fmpq_mpoly_ctx.get(['lam']+list(map(str,z)))
 def fp(e):return fmpq_mpoly(str(e).replace('**','^'),ctx)
 CC=[[fp(v)for v in row]for row in C.tolist()];zero=ctx.constant(0);one=ctx.constant(1)
 @lru_cache(None)
 def pf(ix):
  if not ix:return one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 indices=list(combinations([5,6,8,9,10],2));raw=[pf((0,1,2,3,j,k))for j,k in indices];PP=[primitive(v)for v in raw];H=primitive(pf((0,1,2,3)));assert H and H==fp(rec['H'])and PP==[fp(v)for v in rec['pfaffians']]
 for (j,k),p6 in zip(indices,raw):assert pf(tuple(sorted([0,1,2,3,4,7,j,k])))in [p6,-p6]
 assert PP[2]==-fp(z[0])*H and PP[3]+PP[5]==-fp(z[1])*H and PP[6]==-fp(z[2])*H
 print('FULL_KERNEL_ALL_BOUNDARIES_AND_THREE_IDENTITIES_PASS',name,flush=True)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,including all plane restrictions.','conclusion':'Exactly O2(P,Q),PQ!=1 modulo exchange;O1(h),h!=0;O0,and conjugates,with full ordinary isomorphism criteria and graded automorphisms as in the Ore theorem.','new_exclusion':'All-plane-four residual is empty. Its two-syzygy contraction fixes the commutator;binary-quartic normalization covers three source families;rank six and SS rank four force the quadric restriction to the support line to vanish.','exact_checks':['Binary-quartic shear,diagonal and exchange actions.','Three complete polynomial kernels,including both exceptional minors of the parameter family.','Nine explicit Pfaffian identities force all three restricted-quadric coefficients zero.'],'limitations':['The orbit coverage uses the written algebraically closed binary-quartic argument.','Independent audit and novelty search remain pending.','One-support,c0,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: finite two-support scalar-quarter c1 classification complete')
