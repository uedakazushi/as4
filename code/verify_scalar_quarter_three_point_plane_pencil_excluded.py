"""Exclude the plane-pencil stratum of finite c1 bases with exactly three points."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_plane_pencil_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());constants=proof['constant_cases'];a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('outside_t',[a*b,a*c,a*d,b*(c-d)+a*a,c*d],7,30),('outside_s',[a*b,a*c,a*d,b*(c-d),c*d+a*a],7,30),('outside_ts',[a*b,a*c,a*d,b*(c-d)+a*a,c*d+a*a],7,51),('tangent_b',[a*a,a*c,a*d,b*(c-d),c*d],10,103),('tangent_b_graph',[a*a,a*c,a*d,b*(c-d),c*d+a*b],10,127),('tangent_mid_graph',[a*a,a*b,a*(d-c),b*(c-d)+a*c,c*d],7,21),('p_nonzero_zero',[a*a,a*(c-b),a*d,b*(c-d),c*d],7,26),('p_nonzero_one',[a*a,a*(c-b),a*(d-b),b*(c-d),c*d],7,30),('p_zero_zero',[a*a,a*b,a*d,b*(c-d),c*d],10,127),('p_zero_one',[a*a,a*b,a*(d-c),b*(c-d),c*d],7,0)];cases=[]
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
# Seven constant kernels have deficient symmetric image identically.
for j in[0,1,2,5,6,7,9]:assert all(v==0 for v in cases[j]['H'])
identity_count=0
for ci in[3,4,8]:
 case=cases[ci];rr=case['ring'];H=case['H'];P=case['P'];u=case['u'];W=constants[ci]['witness']
 if ci==3:
  L=[u[6]+2*u[8],u[2]**2*u[8]];targets=[rr.from_expr(v)*H[k]**e for k in[1,2,5]for v,e in zip(L,[2,1])]+[H[j]**2 for j in[0,3,4]]
 elif ci==4:targets=[H[j]**e for j,e in enumerate([3,3,3,2,2,2])]
 else:targets=[h**2 for h in H]
 assert len(W)==len(P)and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(P,W)),rr.zero)==target
 identity_count+=len(targets);print('UNIVERSAL_MEMBERSHIPS_PASS',constants[ci]['name'],len(targets),flush=True)
assert identity_count==21
# The only non-nilpotent kernel still has a square relation or an exponential quotient.
case=cases[3];u=case['u'];F=case['F'];assert F[:,3].subs({u[6]:0,u[8]:0})==u[2]*tensor_quad(a*a)
pi=s.Matrix([[1,0,0,0],[0,1,0,0]]);projection=s.kronecker_product(pi,pi)*F.subs({u[2]:0,u[6]:-2*u[8]},simultaneous=True);assert projection[1:,:].applyfunc(s.expand)==s.zeros(3,11)
h0,h1=1,2
for n in range(2,14):h0,h1=h1,h0+h1
assert h1==610>s.binomial(16,3)==560
r=s.symbols('r');zz=s.symbols('v:7')
for rec in proof['generic_cases']:
 U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['kernel']);assert N.shape==(7,55);assert(M*N.T).applyfunc(s.expand)==s.zeros(256,7)
 kp=rec['kernel_pivot_columns'];kd=s.expand(N[:,kp].det());assert s.expand(kd-s.sympify(rec['kernel_pivot_determinant']))==0
 cm=rec['constraint_minor'];det=DomainMatrix.from_Matrix(M[cm['rows'],cm['cols']]).convert_to(s.QQ_I.poly_ring(r)).det().as_expr();assert s.expand(det-s.sympify(cm['det']))==0
 kn,dn=(r**5,(r-1)**2)if rec['name']=='p_nonzero'else(r*(r-1)**2,r**3*(r-1))
 assert s.cancel(kd/kn).is_number and kd!=0 and s.cancel(det/dn).is_number and det!=0
 B=s.zeros(11)
 for coef,(j,k)in zip(N.T*s.Matrix(zz),ij):B[j,k]=coef;B[k,j]=-coef
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*B*D).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
 print('GENERIC_FULL_KERNEL_H_ZERO_PASS',rec['name'],flush=True)
# Full graph-shear equations on both projective tangent charts.
x,y,t0,s0,vb,vc,vd=s.symbols('x y t0 s0 vb vc vd');ga={b:b+vb*a,c:c+vc*a,d:d+vd*a}
for P,Q,missing,tn,sn in[(a*(c-x*b),a*(d-y*b),a*b,t0+vb*(x-y)+vc-vd,s0+vc*y+vd*x),(a*b,a*(d-r*c),a*c,t0+vb*(1-r),s0+vc*r+vd)]:
 U=[a*a,P,Q,b*(c-d)+t0*missing,c*d+s0*missing];U2=[a*a,P,Q,b*(c-d)+tn*missing,c*d+sn*missing];ZS=s.Matrix.hstack(*map(tensor_quad,U2));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ga,simultaneous=True)))for q in U]);rows=list(ZS.subs({x:0,y:0,r:0,t0:0,s0:0,vb:0,vc:0,vd:0}).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
J=s.Matrix([[1-r,1,-1],[0,r,1]]);assert s.expand(J[:,[0,2]].det()+J[:,[1,2]].det())==2
assert s.Matrix([[0,1,-1],[0,0,0]]).rank()==1 and s.Matrix([[0,0,0],[0,1,1]]).rank()==1
# The zero outside graph contains the four independent coordinate points.
U0=[a*b,a*c,a*d,b*(c-d),c*d]
for j in range(4):assert all(q.subs(dict(zip(Y,s.eye(4)[:,j])))==0 for q in U0)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite base with exactly three reduced points, where U intersects the ideal of their plane in dimension3.','conclusion':'No such AS-regular algebra exists. Hence exactly-three-point finite bases must have intersection dimension2.','constant_kernel_count':10,'generic_kernel_count':2,'identity_count':21,'growth_obstruction':'The sole residual kernel forces an actual square, or a quotient k<a,b>/(a^2) with dimension610 in degree13 versus target560.','coverage':'All outside graphs, all projective tangent directions, both exceptional graph values, and all roots of generic rank minors are covered.','limitations':['The dimension2 plane-intersection stratum and finite supports of size2 or1 remain open, as do c0 and other global strata.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: three-point finite bases cannot have plane-intersection dimension3')
