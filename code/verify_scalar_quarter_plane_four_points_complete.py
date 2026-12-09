"""Classify finite c1 base loci containing four distinct coplanar points."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_plane_four_points_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());constants=proof['constant_cases'];a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('outside_z0',[a*b,a*c,a*d,b*b-c*c+a*a,b*b-d*d],7,30),('outside_z1',[a*b,a*c,a*d,b*b-c*c+a*a,b*b-d*d+a*a],7,51),('tangent_vertex',[a*a,a*c,a*d,b*b-c*c,b*b-d*d],7,0),('tangent_midpoint',[a*a,a*(c-b),a*d,b*b-c*c,b*b-d*d],7,26),('tangent_basepoint',[a*a,a*(c-b),a*(d-b),b*b-c*c,b*b-d*d],10,140),('tangent_graph',[a*a,a*c,a*d,b*b-c*c,b*b-d*d+a*b],7,28)];cases=[]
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
# All six constant strata, including the enlarged ten-dimensional cyclic kernel.
for j in[0,1,2,3,5]:assert all(v==0 for v in cases[j]['H'])
case=cases[4];rr=case['ring'];H=case['H'];P=case['P'];W=constants[4]['witness'];assert len(W)==len(P)and all(len(row)==6 for row in W)
for j in range(6):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(P,W)),rr.zero)==H[j]**2
print('ENLARGED_KERNEL_SIX_NILPOTENCE_IDENTITIES_PASS',flush=True)
x,y,z=s.symbols('x y z');zz=s.symbols('v:7')
for rec in proof['generic_cases']:
 U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['kernel']);assert N.shape==(7,55);assert(M*N.T).applyfunc(s.expand)==s.zeros(256,7)
 kp=rec['kernel_pivot_columns'];kd=s.expand(N[:,kp].det());assert s.expand(kd-s.sympify(rec['kernel_pivot_determinant']))==0
 cm=rec['constraint_minor'];pars=[z]if rec['name']=='outside'else[x,y];det=DomainMatrix.from_Matrix(M[cm['rows'],cm['cols']]).convert_to(s.QQ_I.poly_ring(*pars)).det().as_expr();assert s.expand(det-s.sympify(cm['det']))==0
 if rec['name']=='outside':
  assert s.cancel(kd/(z*(z-1)**2)).is_number and s.cancel(det/z).is_number
 else:
  assert s.cancel(kd/(y**4*(x*x-1)*(y*y-1)**3)).is_number and s.cancel(det/(y*y*(x*x-1)**3)).is_number
 B=s.zeros(11)
 for coef,(j,k)in zip(N.T*s.Matrix(zz),ij):B[j,k]=coef;B[k,j]=-coef
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
 def pf4(indices):
  j,k,l,m=indices;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
 print('GENERIC_ALL_PARAMETER_KERNEL_AND_H_ZERO_PASS',rec['name'],flush=True)
# Exact shears remove both graph coordinates away from the three coordinate vertices.
t0,s0,vb,vc,vd=s.symbols('t0 s0 vb vc vd');U=[a*a,a*(c-x*b),a*(d-y*b),b*b-c*c+t0*a*b,b*b-d*d+s0*a*b];ga={b:b+vb*a,c:c+vc*a,d:d+vd*a};U2=[a*a,a*(c-x*b),a*(d-y*b),b*b-c*c+(t0+2*(vb-x*vc))*a*b,b*b-d*d+(s0+2*(vb-y*vd))*a*b];ZS=s.Matrix.hstack(*map(tensor_quad,U2));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ga,simultaneous=True)))for q in U]);rows=list(ZS.subs({x:0,y:0,t0:0,s0:0,vb:0,vc:0,vd:0}).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5);assert s.expand(T.det())==1
assert s.cancel((t0+2*(vb-x*vc)).subs({vb:-s0/2,vc:(t0-s0)/(2*x)}))==0
assert s.cancel((s0+2*(vb-y*vd)).subs({vb:-t0/2,vd:(s0-t0)/(2*y)}))==0
# The omitted graph-zero case equals the previously classified triangle projection.
G=s.Matrix([[0,-1,-1,-1],[0,1,1,-1],[0,1,-1,1],[1,0,0,0]]);assert G.det()!=0
U0=[a*b,a*c,a*d,b*b-c*c,b*b-d*d];Utri=[a*c-a*b,a*d,b*c-a*b,b*d,c*d];Z0=s.kronecker_product(G,G)*s.Matrix.hstack(*map(tensor_quad,U0));ZT=s.Matrix.hstack(*map(tensor_quad,Utri));assert ZT.row_join(Z0).rank()==5
# Verify that signed permutations preserve the four-point set and enumerate its special orbits.
from itertools import product,permutations
pts=[s.Matrix([1,j,k])for j,k in product([1,-1],repeat=2)]
def projective(v):
 n=next(q for q in v if q!=0);return tuple(s.cancel(q/n)for q in v)
group=[]
for perm in permutations(range(3)):
 for signs in product([1,-1],repeat=3):
  T=s.zeros(3)
  for j,k in enumerate(perm):T[k,j]=signs[j]
  assert {projective(T*v)for v in pts}=={projective(v)for v in pts};group.append(T)
for v,n in[(s.Matrix([1,0,0]),3),(s.Matrix([1,1,0]),6),(s.Matrix([1,1,1]),4)]:assert len({projective(T*v)for T in group})==n
assert json.loads((ROOT/'certificates/scalar_quarter_triangle_support_complete_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite base loci containing four distinct coplanar points.','classification':'Only the already classified triangle family T_theta remains; its base consists of four plane points and one outside point.','generic_charts':['h(a^2)!=0: nonzero graph normalized to one parameter z; full kernel7, all H=0, special z=0,1 checked independently','h(a^2)=0: two-parameter tangent-direction chart, full kernel7 on covered open locus; all H=0'],'constant_strata':'Five seven-dimensional kernels have H identically zero. The enlarged ten-dimensional kernel at a base point has six identities H_j^2 in the full Pfaffian ideal.','generic_rank_certificates':'Explicit constraint minors48 and kernel minors7, with all zero-factor loci covered by separate strata or finite signed permutations.','consequence':'Every c1 finite base with at least four distinct reduced points has four independent reduced points and is already classified. Remaining finite bases have at most three reduced support points.','limitations':['Finite bases with at most three support points, c0 and other global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: finite coplanar four-point bases force the classified triangle family')
