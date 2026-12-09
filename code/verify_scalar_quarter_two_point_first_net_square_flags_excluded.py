"""Complete exclusion of all square-containing flags of the first two-point net."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_first_net_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;p,q,t=s.symbols('p q t');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6))
def model(e,pp,qq,tt):return[a*a,a*(b+e*d),b*d+pp*a*c,c*d,b*c+d*d+qq*a*c+tt*a*d]
def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars);return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())
models=[('n1_b',model(0,p,q,t),[p,q,t],3,1,{p:1,q:0,t:0},-32*s.I*p**4),('n1_b_pzero',model(0,0,q,t),[q,t],5,32,{q:0,t:0},2-2*s.I),('n1_bd',model(1,p,q,t),[p,q,t],3,1,{p:1,q:-1,t:0},32*s.I*p**3),('n1_bd_pzero',model(1,0,q,t),[q,t],4,1,{q:0,t:0},-8*s.I)];identity_count=0
for rec,(name,U,pars,n,kdet,point,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;patch=rec['patch'];rows,cols=patch['constraint_rows'],patch['constraint_cols'];assert len(rows)==len(cols)==55-n;BM=M[rows,cols];B0=BM.subs(point).applyfunc(s.expand);T=(B0.inv()*BM).applyfunc(s.expand);value=detpoly(B0,pars)
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],pars)
 assert s.expand(value-mdet)==0;z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 if name!='n1_bd_pzero':
  def pf4(ix):
   j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
  rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
 else:
  A=s.Matrix([C[j,k]for j,k in rec['real_coordinate_indices']]).jacobian(z);assert s.expand(A.det()+64*s.I)==0;T=s.Matrix(rec['variable_transform']);assert(A*T).applyfunc(s.expand)==s.eye(4);u=s.symbols('u:4');Cr=C.subs(dict(zip(z,T*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);assert Cr==s.Matrix(rec['Cr']);rr,*_=ring([q,t]+list(u),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in Cr.tolist()]
  @lru_cache(None)
  def pf(ix):
   if not ix:return rr.one
   return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
  indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==80 and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in rec['H']];sums=[rr.zero for _ in range(6)]
  for j,k,v in rec['witness']:assert 0<=j<80 and 0<=k<6;sums[k]+=P[j]*rr.from_expr(s.sympify(v.replace('^','**')))
  assert sums==[h*h for h in H];identity_count=6
 print('FULL_POLYNOMIAL_KERNEL_AND_H_OBSTRUCTION_PASS',name,n,flush=True)
assert identity_count==6
# The last flag ell=d: the same five-dimensional polynomial kernel covers p or q nonzero.
rec=proof['families'][4];assert rec['name']=='n1_d'and len(proof['families'])==5;U=[a*a,a*d,b*d+p*a*c,c*d+q*a*b+t*a*c,b*c+d*d];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);assert all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(5,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,5);assert detpoly(N[:,rec['kernel_pivot']],[p,q,t])==1
for patch,point,expected in zip(rec['patches'],[{p:1,q:0,t:0},{p:0,q:1,t:0}],[(-2-2*s.I)*p**3,(2+2*s.I)*q**3]):
 rows,cols=patch['constraint_rows'],patch['constraint_cols'];assert len(rows)==len(cols)==50;BM=M[rows,cols];B0=BM.subs(point).applyfunc(s.expand);T=(B0.inv()*BM).applyfunc(s.expand);value=detpoly(B0,[p,q,t])
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],[p,q,t])
 assert s.expand(value-expected)==0
z=s.symbols('z:5');B=s.zeros(11)
for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
def pf4(ix):
 j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('LAST_FLAG_FULL_FIVE_DIMENSIONAL_KERNEL_PASS',flush=True)
# Both p=q=0 boundary orbits, with full seven-dimensional kernels.
assert len(proof['constants'])==2
for rec,t0,npf in zip(proof['constants'],[0,1],[29,118]):
 U=[a*a,a*d,b*d,c*d+t0*a*c,b*c+d*d];assert all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);u=s.symbols('u:7');C=s.Matrix(rec['C']);Dinv=s.diag(*([1]*5+[s.I]*6));B=Dinv*C*Dinv;M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rank()==48;assert[C[j,k]for j,k in rec['selected_coordinates']]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1);rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in rec['H']]
 if t0==0:assert all(h==0 for h in H)
 else:
  sums=[rr.zero for _ in range(6)]
  for j,k,v in rec['witness']:assert 0<=j<118 and 0<=k<6;sums[k]+=P[j]*rr.from_expr(s.sympify(v.replace('^','**')))
  assert sums==[h*h for h in H];identity_count+=6
 print('LAST_FLAG_FULL_BOUNDARY_KERNEL_PASS',t0,flush=True)
assert identity_count==12
# Six original graph coefficients, with all shears verified before normalization.
p0,q0,s0,t0,v0,w0,vb,vc,vd=s.symbols('p0 q0 s0 t0 v0 w0 vb vc vd');ga={b:b+vb*a,c:c+vc*a,d:d+vd*a}
for e in[0,1]:
 W=[a*a,a*(b+e*d)];U=W+[b*d+p0*a*c+q0*a*d,c*d+s0*a*c+t0*a*d,b*c+d*d+v0*a*c+w0*a*d];V=W+[b*d+p0*a*c+(q0+vb-e*vd)*a*d,c*d+(s0+vd)*a*c+(t0+vc)*a*d,b*c+d*d+(v0+vb)*a*c+(w0+2*vd-e*vc)*a*d];ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(ga,simultaneous=True)))for v in U]);rows=list(ZS.subs(dict.fromkeys([p0,q0,s0,t0,v0,w0,vb,vc,vd],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1;normal={vd:-s0,vc:-t0,vb:-q0-e*s0};V0=[s.expand(v.subs(normal,simultaneous=True))for v in V];expected=model(e,p0,v0-q0-e*s0,w0-2*s0+e*t0);assert all(s.expand(v-w)==0 for v,w in zip(V0,expected))
# The ell=d graph and its last nonzero coefficient normalization.
W=[a*a,a*d];U=W+[b*d+p0*a*b+q0*a*c,c*d+s0*a*b+t0*a*c,b*c+d*d+v0*a*b+w0*a*c];V=W+[b*d+(p0+vd)*a*b+q0*a*c,c*d+s0*a*b+(t0+vd)*a*c,b*c+d*d+(v0+vc)*a*b+(w0+vb)*a*c];ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(ga,simultaneous=True)))for v in U]);rows=list(ZS.subs(dict.fromkeys([p0,q0,s0,t0,v0,w0,vb,vc,vd],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1;normal={vd:-p0,vc:-v0,vb:-w0};expected=W+[b*d+q0*a*c,c*d+s0*a*b+(t0-p0)*a*c,b*c+d*d];assert all(s.expand(v.subs(normal,simultaneous=True)-w)==0 for v,w in zip(V,expected))
AA=s.symbols('AA',nonzero=True);U0=[a*a,a*d,b*d,c*d+t*a*c,b*c+d*d];U1=[AA**2*a*a,AA*a*d,b*d,c*d+AA*t*a*c,b*c+d*d];assert all(s.expand(v.subs(a,AA*a)-w)==0 for v,w in zip(U0,U1))
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,two-point net N1 and all square-containing flags.','conclusion':'All remaining flags ell=b,b+d,d are excluded. Together with316, N1 has no square-containing flag.','polynomial_kernel_dimensions':[3,5,3,4,5],'constant_kernel_dimensions':[7,7],'identity_count':12,'coverage':'All original six-coefficient graphs; no omitted values of p,q,t; both zero and nonzero last-coefficient boundary orbits.','limitations':['Independent audit and novelty search remain pending.','Flags without a^2, N2,N3, plane-intersection dimension1, one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all first-net square-containing flags excluded')
