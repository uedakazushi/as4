"""Exclude the coordinate-flag stratum of finite three-point c1 bases."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_coordinate_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());constants=proof['constant_cases'];a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('both_zero0',[a*a,a*b,b*c,b*d,c*d],10,141),('both_zero1',[a*a,a*b,b*c,b*d+a*d,c*d],10,164),('one_zero0',[a*a,a*b,b*c+a*d,b*d,c*d],7,111),('one_zero1',[a*a,a*b,b*c+a*d,b*d+a*d,c*d],7,122)];cases=[]
for rec,(name,U,n,npf)in zip(constants,expected):
 u=s.symbols('u:'+str(n));assert rec['name']==name and list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);C=s.Matrix(rec['C']);B=Dinv*C*Dinv
 M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1])==55-n
 assert len(rec['selected_coordinates'])==n and [C[j,k]for j,k in rec['selected_coordinates']]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and [list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']] and H==[rr.from_expr(s.sympify(v))for v in rec['H']]
 F=(Z*B).applyfunc(s.expand);cases.append({'u':u,'C':C,'Z':Z,'F':F,'P':P,'H':H,'ring':rr});print('FULL_KERNEL_PASS',name,n,flush=True)
identity_count=0
for ci,case in enumerate(cases):
 rr=case['ring'];u=case['u'];H=case['H'];P=case['P'];W=constants[ci]['witness']
 if ci==0:
  L=[u[1],u[5],u[6]];targets=[rr.from_expr(v)*H[k]**e for k,e in[(3,2),(4,2),(5,1)]for v in L]+[H[j]**2 for j in[0,1,2]]
 elif ci==1:
  L=[u[1],u[3],u[6]+u[7]];targets=[rr.from_expr(v)*H[k]**2 for k in[2,3,4,5]for v in L]+[H[j]**2 for j in[0,1]]
 else:targets=[h**2 for h in H]
 assert len(W)==len(P)and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(P,W)),rr.zero)==target
 identity_count+=len(targets);print('UNIVERSAL_MEMBERSHIPS_PASS',constants[ci]['name'],len(targets),flush=True)
assert identity_count==38
# On both residual strata kill b,d; every source relation is a multiple of a^2.
pi=s.Matrix([[1,0,0,0],[0,0,1,0]])
for ci in[0,1]:
 case=cases[ci];u=case['u'];sub={u[1]:0,u[5]:0,u[6]:0}if ci==0 else{u[1]:0,u[3]:0,u[7]:-u[6]};F=s.kronecker_product(pi,pi)*case['F'].subs(sub,simultaneous=True);assert F[1:,:].applyfunc(s.expand)==s.zeros(3,11)
# A universal constant minor proves the five-dimensional generic kernel at every r.
r=s.symbols('r');rec=proof['generic'];U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(5,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,5)
kd=s.expand(N[:,rec['kernel_pivot']].det());assert kd==128*s.I
assert len(rec['constraint_rows'])==len(rec['constraint_cols'])==50;det=DomainMatrix.from_Matrix(M[rec['constraint_rows'],rec['constraint_cols']]).convert_to(s.QQ_I.poly_ring(r)).det().as_expr();assert s.expand(det)==-2-2*s.I
zz=s.symbols('v:5');B=s.zeros(11)
for coef,(j,k)in zip(N.T*s.Matrix(zz),ij):B[j,k]=coef;B[k,j]=-coef
D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
def pf4(ix):
 j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
# Remove three of the six graph coefficients by exact shears.
al,be,ga,de,ep,ze,t,v,w=s.symbols('al be ga de ep ze t v w');U=[a*a,a*b,b*c+al*a*c+be*a*d,b*d+ga*a*c+de*a*d,c*d+ep*a*c+ze*a*d];U2=[a*a,a*b,b*c+(al+t)*a*c+be*a*d,b*d+ga*a*c+(de+t)*a*d,c*d+(ep+w)*a*c+(ze+v)*a*d];subst={b:b+t*a,c:c+v*a,d:d+w*a};ZS=s.Matrix.hstack(*map(tensor_quad,U2));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(subst,simultaneous=True)))for q in U]);rows=list(ZS.subs(dict.fromkeys([al,be,ga,de,ep,ze,t,v,w],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
h0,h1=1,2
for n in range(2,14):h0,h1=h1,h0+h1
assert h1==610>s.binomial(16,3)==560
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite three-point base, with U intersect aV equal to <a^2,ab> after placing its support at b,c,d in a=0.','conclusion':'This coordinate-flag stratum is empty.','normal_forms':'U=(a^2,ab,bc+beta*ad,bd+gamma*ac+delta*ad,cd); beta*gamma!=0 gives beta=gamma=1 and delta arbitrary; four boundary representatives cover beta*gamma=0.','identity_count':38,'all_parameter_kernel':'Five-dimensional kernel for every delta, verified by constant constraint minor -2-2i and kernel minor128i; all H vanish.','boundary_obstructions':'Two seven-dimensional kernels have H_j^2 in the Pfaffian ideal. Both ten-dimensional kernels force a free two-generator quotient modulo one square, violating degree13 growth.','limitations':['The other five plane-intersection flags and finite supports of size2 or1 remain open, as do c0 and other global strata.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: coordinate-flag stratum of three-point finite bases excluded')
