"""Exclude the full <ab,ac> flag for the first two-point plane net."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_first_net_transverse_axis_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,u,v,w,x,y=s.symbols('t u v w x y');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6))
def model(tt,uu,vv,ww,xx):return[a*b,a*c,b*d+tt*a*a+uu*a*d,c*d+vv*a*a+ww*a*d,b*c+d*d+xx*a*a]
def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars);return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())
models=[('trans_d_delta',model(t,1,1,w,x),[t,w,x],2,1,{t:2,w:3,x:5},(-32+32*s.I)*(t*w-1)**3),('trans_d_k1',model(1,1,w,w,x),[w,x],5,32,{w:0,x:0},(-1-s.I)*(x+1)**3/2),('trans_d_k0',model(0,1,0,w,1),[w],5,32,{w:0},(-1-s.I)/2),('trans_d_x0',model(1,0,v,0,0),[v],5,32,{v:0},(-1-s.I)/2),('trans_d_x1',model(1,0,v,0,1),[v],5,32,{v:0},-s.I/2)]
assert len(proof['families'])==5
for rec,(name,U,pars,n,kdet,point,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v0)-w0)==0 for v0,w0 in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;patch=rec.get('patch',rec);rows,cols=patch['constraint_rows'],patch['constraint_cols'];assert len(rows)==len(cols)==55-n;BM=M[rows,cols];B0=BM.subs(point).applyfunc(s.expand);T=(B0.inv()*BM).applyfunc(s.expand);value=detpoly(B0,pars)
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],pars)
 assert s.expand(value-mdet)==0;z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_KERNEL_ALL_PARAMETERS_H_ZERO_PASS',name,n,flush=True)
# Full six-parameter graph, normalized by the only remaining shear.
z0=s.symbols('z0');U=[a*b,a*c,b*d+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a+y*a*d];V=[a*b,a*c,b*d+(t+u*z0)*a*a+u*a*d,c*d+(v+w*z0)*a*a+w*a*d,b*c+d*d+(x+y*z0+z0*z0)*a*a+(y+2*z0)*a*d];ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q0.subs(d,d+z0*a)))for q0 in U]);rows=list(ZS.subs(dict.fromkeys([t,u,v,w,x,y,z0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1;assert all(s.expand(q0.subs(z0,-y/2)-q1)==0 for q0,q1 in zip(V,model(t-u*y/2,u,v-w*y/2,w,x-y*y/4)))
# All diagonal weights, retaining the constraint BC=D^2 of the plane-net stabilizer.
AA,BB,DD=s.symbols('AA BB DD',nonzero=True);CC=DD**2/BB;g={a:AA*a,b:BB*b,c:CC*c,d:DD*d};U=model(t,u,v,w,x);V=model(AA**2*t/(BB*DD),AA*u/BB,AA**2*v/(CC*DD),AA*w/CC,AA**2*x/DD**2);scales=[AA*BB,AA*CC,BB*DD,CC*DD,DD**2];assert all(s.cancel(q0.subs(g,simultaneous=True)-scale*q1)==0 for q0,q1,scale in zip(U,V,scales))
# No additional affine base point in any of the displayed parameter ranges.
ss,kk=s.symbols('ss kk');assert s.expand(w*(t+ss)-(1+w*ss))==t*w-1;assert s.expand((ss*ss+x)-(ss-1)*(ss+1))==x+1;assert s.expand((ss*ss+1)-ss*ss)==1
assert s.expand((ss*ss+x).subs(ss,-kk))==kk**2+x
# The two affine linear equations in the Delta-zero chart agree at their unique root.
assert s.expand((kk*w+w*ss).subs(ss,-kk))==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1, finite exactly two-point support, first plane net N1 and flag U intersect aV=<ab,ac>.','conclusion':'This entire square-free transverse-axis flag is empty.','full_polynomial_kernel_dimensions':[2,5,5,5,5],'coverage':'All six original graph coefficients; five normalized families cover Delta nonzero, both Delta-zero affine-root cases and all zero linear-coefficient cases. The only excluded factors are precisely the stated finite-two-point conditions.','limitations':['Independent audit and novelty search remain pending.','Other N1 square-free flags,N2,N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full first-net transverse-axis flag excluded')
