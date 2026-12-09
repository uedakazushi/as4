"""Full <ac,ad> flag: seven polynomial families and six constant boundary types."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_first_net_transverse_coordinate_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,u,v,w,x,y=s.symbols('t u v w x y');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));Di=s.diag(*([1]*5+[s.I]*6));identity_count=0
def model(tt,uu,vv,ww,xx,yy):return[a*c,a*d,b*d+tt*a*a+uu*a*b,c*d+vv*a*a+ww*a*b,b*c+d*d+xx*a*a+yy*a*b]
def constraint(U):
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);return Z,M
def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars);return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())
def hzero(C):
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
def memberships(C,vs,rec,npf,skip):
 rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v0)for v0 in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(q0))for q0 in rec['pfaffians']]and H==[rr.from_expr(s.sympify(q0))for q0 in rec['H']];assert all(h==0 for h in H[:skip]);targets=[h*h for h in H[skip:]];sums=[rr.zero for _ in targets]
 for j,k,q0 in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);sums[k]+=P[j]*rr.from_expr(s.sympify(q0.replace('^','**')))
 assert sums==targets;return len(targets)
models=[('trans_b_reduced_x1',model(t,u,0,1,1,y),[t,u,y],3,1,{t:0,u:0,y:0},8*s.I),('trans_b_reduced_x0',model(1,u,0,1,0,y),[u,y],3,8,{u:0,y:0},-16*s.I),('trans_b_y1v1',model(t,u,1,0,0,1),[t,u],4,1,{t:0,u:0},-2*s.I),('trans_b_y1v0',model(1,u,0,0,0,1),[u],5,32,{u:0},(1+s.I)/2),('trans_b_u1v1',model(0,1,1,0,x,0),[x],4,16,{x:2},-4*s.I),('trans_b_u1v0',model(0,1,0,0,x,0),[x],5,32,{x:2},(1+s.I)*x**3/2),('trans_b_zero_x1t1',model(1,0,v,0,1,0),[v],5,32*v**5,{v:2},(1-s.I)*v**4/2)]
assert len(proof['families'])==7
for rec,(name,U,pars,n,kdet,point,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(q0)-q1)==0 for q0,q1 in zip(rec['U'],U));Z,M=constraint(U);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;BM=M[rows,cols];B0=BM.subs(point).applyfunc(s.expand);T=(B0.inv()*BM).applyfunc(s.expand);value=detpoly(B0,pars)
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],pars)
 assert s.expand(value-mdet)==0;z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 if 'witness'not in rec:hzero(C)
 else:
  co=s.symbols('u:4');A=s.Matrix([C[j,k]for j,k in rec['real_coordinate_indices']]).jacobian(z);assert s.expand(A.det()-(1 if name=='trans_b_y1v1'else 16))==0;T=s.Matrix(rec['variable_transform']);assert(A*T).applyfunc(s.expand)==s.eye(4);Cr=C.subs(dict(zip(z,T*s.Matrix(co))),simultaneous=True).applyfunc(s.expand);assert Cr==s.Matrix(rec['Cr']);identity_count+=memberships(Cr,pars+list(co),rec,135 if name=='trans_b_y1v1'else 112,1)
 print('FULL_POLYNOMIAL_KERNEL_AND_OBSTRUCTION_PASS',name,n,flush=True)
constant_models=[('011',0,1,1,5),('001',0,0,1,7),('100',1,0,0,7),('010',0,1,0,5),('110',1,1,0,5),('101',1,0,1,7)];assert len(proof['constants'])==6
for rec,(suffix,t0,v0,x0,n)in zip(proof['constants'],constant_models):
 assert rec['name']=='trans_b_zero_'+suffix;U=model(t0,0,v0,0,x0,0);assert all(s.expand(s.sympify(q0)-q1)==0 for q0,q1 in zip(rec['U'],U));Z,M=constraint(U);assert DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rank()==55-n;co=s.symbols('u:'+str(n));C=s.Matrix(rec['C']);assert[C[j,k]for j,k in rec['selected_coordinates']]==list(co);B=Di*C*Di;assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 if'witness'in rec:identity_count+=memberships(C,list(co),rec,122 if suffix=='100'else 140,0)
 else:hzero(C)
 print('FULL_CONSTANT_KERNEL_AND_OBSTRUCTION_PASS',suffix,n,flush=True)
assert identity_count==22
# Full graph shear and all torus weights used for the complete support partition.
z0=s.symbols('z0');U=model(t,u,v,w,x,y);V=model(t+u*z0,u,v+w*z0,w,x+y*z0,y);ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q0.subs(b,b+z0*a)))for q0 in U]);rows=list(ZS.subs(dict.fromkeys([t,u,v,w,x,y,z0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
AA,BB,DD=s.symbols('AA BB DD',nonzero=True);CC=DD**2/BB;g={a:AA*a,b:BB*b,c:CC*c,d:DD*d};V=model(AA**2*t/(BB*DD),AA*u/DD,AA**2*v/(CC*DD),AA*BB*w/(CC*DD),AA**2*x/DD**2,AA*BB*y/DD**2);scales=[AA*CC,AA*DD,BB*DD,CC*DD,DD**2];assert all(s.cancel(q0.subs(g,simultaneous=True)-scale*q1)==0 for q0,q1,scale in zip(U,V,scales))
# Reducedness at b and c follows from these full local Jacobian determinants.
Jb=s.Matrix([[s.diff(q0,z).subs({a:0,b:1,c:0,d:0})for z in[a,c,d]]for q0 in U[2:]]);assert s.expand(Jb.det()-w)==0;Jc=s.Matrix([[s.diff(q0,z).subs({a:0,b:0,c:1,d:0})for z in[a,b,d]]for q0 in[U[0],U[3],U[4]]]);assert Jc.det()==-1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite exactly two-point support,first plane net N1 and flag U intersect aV=<ac,ad>.','conclusion':'The whole transverse coordinate flag is empty, including every nonreduced boundary.','polynomial_kernel_count':7,'constant_kernel_count':6,'identity_count':22,'coverage':'Seven normalized polynomial families and six constants; all original six coefficients; all actual rank and coordinate-map boundary values.','limitations':['Independent audit and novelty search remain pending.','The remaining N1 transverse directions,N2,N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full first-net transverse coordinate flag excluded')
