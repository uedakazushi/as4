"""Full balanced zero-direction flag, including every rank-jump boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_first_net_balanced_zero_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,u,v,w,x=s.symbols('t u v w x');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));Delta=t*w-u*v;L=t*t+x

def model(tt,uu,vv,ww,xx):return[a*(c-b),a*d,b*d+tt*a*a+uu*a*b,c*d+vv*a*a+ww*a*b,b*c+d*d+xx*a*a]
def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars);return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())
def minor(M,rec,pars,point,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;B=M[rows,cols];B0=B.subs(point).applyfunc(s.expand);T=(B0.inv()*B).applyfunc(s.expand);value=detpoly(B0,pars)
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],pars)
 assert s.expand(value-expected)==0;return s.expand(value)
models=[
 ('trans_full_rzero',model(t,u,v,w,x),[t,u,v,w,x],1,1,{t:0,u:1,v:1,w:0,x:0},-256*(u-w)*Delta**3),
 ('rzero_equal_slopes',model(t,1,v,1,x),[t,v,x],2,1,{t:0,v:1,x:0},(-32+32*s.I)*v*(t-v)**3),
 ('rzero_delta0',model(t,1,t*w,w,x),[t,w,x],3,1,{t:0,w:2,x:1},-8*s.I*w*L**3*(w-1)**2),
 ('rzero_delta0_w0',model(t,1,0,0,x),[t,x],3,1,{t:0,x:1},8*L**3),
 ('rzero_delta0_w1',model(t,1,t,1,x),[t,x],5,32,{t:0,x:1},(-1+s.I)*L**3/2),
 ('rzero_zero_slopes',model(1,0,v,0,x),[v,x],3,1,{v:2,x:3},-8*s.I*v*(v-1)**2),
 ('rzero_zero_slopes_v0',model(1,0,0,0,x),[x],3,1,{x:0},8),
 ('rzero_zero_slopes_v1',model(1,0,1,0,x),[x],5,32,{x:0},(-1+s.I)/2)];assert len(proof['families'])==8
for rec,(name,U,pars,n,kdet,point,m0) in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(q0)-q1)==0 for q0,q1 in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;mm=minor(M,rec,pars,point,m0,n)
 if name=='rzero_equal_slopes':
  mp=minor(M,rec['patches'][0],pars,{t:1,v:0,x:0},(-32+32*s.I)*t*(t-v)**3,n);assert s.expand((mp-mm)/(-32+32*s.I)-(t-v)**4)==0
 z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_KERNEL_AND_H_ZERO_PASS',name,n,flush=True)
# Exact original graph normalizations, checked as equal spaces with invertible column matrices.
y,z0,AA=s.symbols('y z0 AA');U=model(t,u,v,w,x);U[-1]+=y*a*b
V=model(t+u*z0,u,v+w*z0,w,x+y*z0+z0*z0);V[-1]+=(y+2*z0)*a*b
ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs({b:b+z0*a,c:c+z0*a},simultaneous=True)))for q in U]);rows=list(ZS.subs(dict.fromkeys([t,u,v,w,x,y,z0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert (ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
expected=model(t-u*y/2,u,v-w*y/2,w,x-y*y/4);assert all(s.expand(q.subs(z0,-y/2)-p)==0 for q,p in zip(V,expected))
U=model(t,u,v,w,x);V=model(AA*AA*t,AA*u,AA*AA*v,AA*w,AA*AA*x);assert all(s.expand(q.subs(a,AA*a)-scale*p)==0 for q,p,scale in zip(U,V,[AA,AA,1,1,1]))
V=model(v,w,t,u,x);ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs({b:c,c:b},simultaneous=True)))for q in U]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
ss=s.symbols('ss');assert s.expand(w*(t+u*ss)-u*(v+w*ss)-Delta)==0
assert s.expand((ss*ss+x).subs(ss,-t)-L)==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite exactly two-point support,N1=<bd,cd,bc+d²>,U intersect aV=<a(c-b),ad>.','conclusion':'The entire balanced zero-direction flag is empty.','full_polynomial_kernel_dimensions':[1,2,3,3,5,3,3,5],'covering_identity_count':1,'coverage':'All six graph coefficients; all finite-support values; both genuine rank-five jumps and both complementary rank-three boundary charts.','limitations':['Independent audit and novelty search remain pending.','The nonzero balanced N1 direction,N2,N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full balanced zero-direction flag excluded')
