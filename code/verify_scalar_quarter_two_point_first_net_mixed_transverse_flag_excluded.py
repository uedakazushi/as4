"""Six complete polynomial kernels for the <ac,a(d-b)> transverse flag."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_first_net_mixed_transverse_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,v,w,x,y=s.symbols('t v w x y');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));Kap=t*w*w+v*v;Delta=w*(x-t)-v*y
def model(tt,vv,ww,xx,yy):return[a*c,a*(d-b),b*d+tt*a*a,c*d+vv*a*a+ww*a*b,b*c+d*d+xx*a*a+yy*a*b]
def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars);return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())
def minor(M,rec,pars,point,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;B=M[rows,cols];B0=B.subs(point).applyfunc(s.expand);T=(B0.inv()*B).applyfunc(s.expand);value=detpoly(B0,pars)
 for ix in T.strongly_connected_components():value*=detpoly(T[ix,ix],pars)
 assert s.expand(value-expected)==0;return s.expand(value)
models=[('trans_bd_full',model(t,v,w,x,y),[t,v,w,x,y],1,1),('trans_bd_K0',model(-v*v,v,1,x,y),[v,x,y],2,1),('trans_bd_D0',model(t,v,1,t+v*y,y),[t,v,y],3,8),('trans_bd_w0v1',model(t,1,0,x,0),[t,x],3,8),('trans_bd_wv0y1',model(t,0,0,x,1),[t,x],5,32),('trans_bd_wvy0',model(t,0,0,t+1,0),[t],5,32)];assert len(proof['families'])==6
for rec,(name,U,pars,n,kdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(q0)-q1)==0 for q0,q1 in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0
 if name=='trans_bd_full':minor(M,rec,pars,{t:2,v:3,w:5,x:7,y:11},256*Kap*Delta**2,n)
 elif name=='trans_bd_K0':minor(M,rec,pars,{v:1,x:3,y:2},(32-32*s.I)*(v*v-v*y+x)**3,n)
 elif name=='trans_bd_D0':
  k0=t+v*v;l0=t*v+k0*y;m1=minor(M,rec['patches'][0],pars,{t:1,v:0,y:0},-16*s.I*k0**2*(l0-k0),n);m2=minor(M,rec['patches'][1],pars,{t:1,v:0,y:1},(-16-16*s.I)*k0**2*l0,n);assert s.expand(m1/(16*s.I)+m2/(-16-16*s.I)-k0**3)==0
 elif name=='trans_bd_w0v1':
  m1=minor(M,rec['patches'][0],pars,{t:0,x:0},-16*s.I*(x-1),n);m2=minor(M,rec['patches'][1],pars,{t:0,x:1},(-16-16*s.I)*x,n);assert s.expand(m1/(16*s.I)+m2/(-16-16*s.I)-1)==0
 elif name=='trans_bd_wv0y1':
  f=x*x-t*x+t;g=t*(x-t);ell=t+(x-t)**2;m0=minor(M,rec,pars,{t:2,x:3},s.I*f**3/2,n);m1=minor(M,rec['patches'][0],pars,{t:4,x:2},(1+s.I)*g**3/2,n);assert s.expand(f-g-ell)==0;assert s.expand((2*m0/s.I)*(f*f-5*f*g+10*g*g)-(2*m1/(1+s.I))*(10*f*f-5*f*g+g*g)-ell**5)==0
 else:
  m0=minor(M,rec,pars,{t:2},s.I*(t+1)**3/2,n);m1=minor(M,rec['patches'][0],pars,{t:-1},(1+s.I)*t**3/2,n);assert s.expand((2*m0/s.I)*(1-3*t+6*t*t)-(2*m1/(1+s.I))*(10+15*t+6*t*t)-1)==0
 z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_KERNEL_COMPLETE_MINOR_COVER_AND_H_ZERO_PASS',name,n,flush=True)
# Original six-coefficient graph and exact simultaneous shear.
al,be,ga,de,ep,ze,z0=s.symbols('al be ga de ep ze z0');U=[a*c,a*(d-b),b*d+al*a*a+be*a*b,c*d+ga*a*a+de*a*b,b*c+d*d+ep*a*a+ze*a*b];V=[a*c,a*(d-b),b*d+(al+be*z0+z0*z0)*a*a+(be+2*z0)*a*b,c*d+(ga+de*z0)*a*a+de*a*b,b*c+d*d+(ep+ze*z0+z0*z0)*a*a+(ze+2*z0)*a*b];shift={b:b+z0*a,d:d+z0*a};ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q0.subs(shift,simultaneous=True)))for q0 in U]);rows=list(ZS.subs(dict.fromkeys([al,be,ga,de,ep,ze,z0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1;expected=model(al-be*be/4,ga-de*be/2,de,ep-ze*be/2+be*be/4,ze-be);assert all(s.expand(q0.subs(z0,-be/2)-q1)==0 for q0,q1 in zip(V,expected))
AA=s.symbols('AA',nonzero=True);U=model(t,v,w,x,y);V=model(AA*AA*t,AA*AA*v,AA*w,AA*AA*x,AA*y);assert all(s.expand(q0.subs(a,AA*a)-scale*q1)==0 for q0,q1,scale in zip(U,V,[AA,AA,1,1,1]))
# Exact affine base-point identities that give the six exhaustive cases.
ss=s.symbols('ss');assert s.expand(w*(ss*ss+t)-(ss*(v+w*ss)-v*ss))==t*w
assert s.expand(w*w*(ss*ss+t)-(w*ss-v)*(v+w*ss)-Kap)==0
assert s.expand(w*((ss*ss+x+y*ss)-(ss*ss+t))-y*(v+w*ss)-Delta)==0
assert s.expand((ss*ss+t).subs(ss,t-x)-t-(x-t)**2)==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite exactly two-point support,first plane net N1 and flag U intersect aV=<ac,a(d-b)>.','conclusion':'The entire five-parameter normalized flag is empty.','full_polynomial_kernel_dimensions':[1,2,3,3,5,5],'covering_identity_count':4,'coverage':'All six original graph coefficients; every finite-support parameter range; four explicit complementary-minor identities including a fifth-power finite-support identity.','limitations':['Independent audit and novelty search remain pending.','The last N1 transverse direction family,N2,N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full mixed transverse flag excluded')
