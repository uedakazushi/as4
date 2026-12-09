"""Seven full kernels and five covering identities for the balanced N2 flag."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_second_net_balanced_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,v,w,x,y=s.symbols('t v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));Kap=v*v-v*w*y+w*w*x;Delta=w*(x-t)-v*y

def G(tt,vv,ww,xx,yy):return[a*(b-c),a*(d-b),b*c+tt*a*a,d*(b-c)+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def detpoly(B,pars):
 dom=s.QQ_I.poly_ring(*pars);M=DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(dom).to_list();n=len(M);factor=dom.one
 while n:
  rn=[sum(bool(v)for v in row)for row in M];cn=[sum(bool(M[i][j])for i in range(n))for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(n)for j in range(n)if M[i][j] and M[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices)
  if i:M[0],M[i]=M[i],M[0];factor=-factor
  if j:
   for row in M:row[0],row[j]=row[j],row[0]
   factor=-factor
  p=M[0][0];factor*=p;inv=dom.exquo(dom.one,p);top=M[0];M=[[M[i][j]-M[i][0]*inv*top[j]if M[i][0]and top[j]else M[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 value=dom.one if not n else DomainMatrix(M,(n,n),dom).det();return dom.to_sympy(factor*value)
def minor(M,rec,pars,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=detpoly(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)
models=[('N2_trans_balanced',G(t,v,w,x,y),[t,v,w,x,y],1,1),('N2_balanced_K0',G(t,v,1,v*y-v*v,y),[t,v,y],2,1),('N2_balanced_D0',G(t,v,1,t+v*y,y),[t,v,y],3,64),('N2_balanced_w0v1',G(t,1,0,x,0),[t,x],3,1),('N2_balanced_wv0y1',G(t,0,0,x,1),[t,x],5,(2*(4*x-1))**5),('N2_balanced_wv0y1xquarter',G(t,0,0,s.Rational(1,4),1),[t],5,1024),('N2_balanced_wvy0',G(t,0,0,t+1,0),[t],5,32)];assert len(proof['families'])==7
for rec,(name,U,pars,n,kdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0
 def mm(which,expected):return minor(M,rec if which is None else rec['patches'][which],pars,expected,n)
 if name=='N2_trans_balanced':mm(None,256*Kap*Delta**2)
 elif name=='N2_balanced_K0':mm(None,(64+64*s.I)*(t+v*v)**3)
 elif name=='N2_balanced_D0':
  kk=t+v*v;ell=t*v+kk*y;m1=mm(0,32*s.I*kk*ell**2);m2=mm(3,-64*kk*(ell**2-kk**2));assert s.expand(m1/(32*s.I)+m2/64-kk**3)==0
 elif name=='N2_balanced_w0v1':
  m1=mm(0,32*s.I*x*x);m2=mm(1,-64*(x*x-1));assert s.expand(m1/(32*s.I)+m2/64-1)==0
 elif name=='N2_balanced_wv0y1':
  rr=4*x-1;f=x*x-t*x+t;g=t*(x-t);ell=t+(x-t)**2;m0=mm(None,(1-s.I)*rr*f**3/2);m1=mm(0,-s.I*rr*g**3);assert s.expand(f-g-ell)==0;assert s.expand(2*m0/(1-s.I)*(f*f-5*f*g+10*g*g)-m1/(-s.I)*(10*f*f-5*f*g+g*g)-rr*ell**5)==0
 elif name=='N2_balanced_wv0y1xquarter':
  mm(None,(1+s.I)*(12*t+1)**3/2048);mm(0,-t**3*(4*t-1)**3/16);brec=proof['bezout'][0];assert s.expand(s.sympify(brec['f'])-(12*t+1)**3)==0 and s.expand(s.sympify(brec['g'])-(t*(4*t-1))**3)==0
  assert s.expand(s.sympify(brec['a'])*s.sympify(brec['f'])+s.sympify(brec['b'])*s.sympify(brec['g'])-1)==0
 else:
  mm(None,4*t**3);mm(0,(2-2*s.I)*(t+1)**4);brec=proof['bezout'][1];assert s.expand(s.sympify(brec['f'])-t**3)==0 and s.expand(s.sympify(brec['g'])-(t+1)**4)==0;assert s.expand(s.sympify(brec['a'])*s.sympify(brec['f'])+s.sympify(brec['b'])*s.sympify(brec['g'])-1)==0
 z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(phase*B*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_KERNEL_COMPLETE_COVER_AND_H_ZERO_PASS',name,n,flush=True)
# All six original graph coefficients and the common-root-preserving shear.
u,z0,al=s.symbols('u z0 al');U=G(t,v,w,x,y);U[2]+=u*a*b;V=G(t+u*z0+z0*z0,v+w*z0,w,x+y*z0+z0*z0,y+2*z0);V[2]+=(u+2*z0)*a*b;ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs({b:b+z0*a,c:c+z0*a,d:d+z0*a},simultaneous=True)))for q in U]);rows=list(ZS.subs(dict.fromkeys([t,u,v,w,x,y,z0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1;expected=G(t-u*u/4,v-w*u/2,w,x-y*u/2+u*u/4,y-u);assert all(s.expand(q.subs(z0,-u/2)-p)==0 for q,p in zip(V,expected))
U=G(t,v,w,x,y);V=G(al*al*t,al*al*v,al*w,al*al*x,al*y);assert all(s.expand(q.subs(a,al*a)-factor*p)==0 for q,p,factor in zip(U,V,[al,al,1,1,1]))
ss=s.symbols('ss');assert s.expand(w*w*(ss*ss+x+y*ss)-(w*ss+w*y-v)*(v+w*ss)-Kap)==0;assert s.expand(w*((ss*ss+x+y*ss)-(ss*ss+t))-y*(v+w*ss)-Delta)==0;assert s.expand(Kap-w*Delta-(t*w*w+v*v))==0;assert s.expand((ss*ss+t).subs(ss,t-x)-(t+(x-t)**2))==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite two-point support,N2=<bc,d(b-c),d²>,U intersect aV=<a(b-c),a(d-b)>.','conclusion':'The entire balanced transverse flag is excluded.','full_polynomial_kernel_dimensions':[1,2,3,3,5,5,5],'covering_identity_count':5,'coverage':'All six graph coefficients and all finite parameters, including4x=1 andt=-1; five explicit minor-cover identities.','limitations':['Independent audit and novelty search remain pending.','The parameterized N2 square-free flag,all N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: entire balanced second-net flag excluded')
