"""All finite-support parameters of the second-net transverse axis flag."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_second_net_transverse_axis_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,u,v,w,x=s.symbols('t u v w x');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));Kap=v*v+w*w*x;Delta=t*w-u*v

def G(tt,uu,vv,ww,xx):return[a*b,a*c,b*c+tt*a*a+uu*a*d,d*(b-c)+vv*a*a+ww*a*d,d*d+xx*a*a]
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
models=[('N2_trans_axis',G(t,u,v,w,x),[t,u,v,w,x],1,1,-256*Kap*Delta**2),('N2_axis_K0',G(t,u,v,1,-v*v),[t,u,v],2,1,(-64-64*s.I)*(t-u*v)**3),('N2_axis_D0',G(u*v,u,v,1,x),[u,v,x],3,1,-16*(v*v+x)**3),('N2_axis_w0v1',G(t,0,1,0,x),[t,x],3,1,-16),('N2_axis_vw0u1',G(t,1,0,0,x),[t,x],5,(2*x)**5,4*s.I*x*(t*t+x)**3),('N2_axis_vw0u1x0',G(t,1,0,0,0),[t],5,32,4*t**6),('N2_axis_uvw0',G(1,0,0,0,x),[x],5,32,4)];assert len(proof['families'])==7
for rec,(name,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(v)-w)==0 for v,w in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));B=s.zeros(11)
 for value,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=value;B[k,j]=-value
 C=(phase*B*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C[j,k]*C[l,m]-C[j,l]*C[k,m]+C[j,m]*C[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6));print('FULL_KERNEL_AND_H_ZERO_PASS',name,n,flush=True)
# Exact all-six-graph shear and the two independent relative scalings.
y,z0,al,de=s.symbols('y z0 al de');U=G(t,u,v,w,x);U[-1]+=y*a*d;V=G(t+u*z0,u,v+w*z0,w,x+y*z0+z0*z0);V[-1]+=(y+2*z0)*a*d;ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(d,d+z0*a)))for q in U]);rows=list(ZS.subs(dict.fromkeys([t,u,v,w,x,y,z0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1;expected=G(t-u*y/2,u,v-w*y/2,w,x-y*y/4);assert all(s.expand(q.subs(z0,-y/2)-p)==0 for q,p in zip(V,expected))
U=G(t,u,v,w,x);V=G(al*al*t,al*de*u,al*al*v/de,al*w,al*al*x/(de*de));assert all(s.cancel(q.subs({a:al*a,d:de*d},simultaneous=True)-factor*p)==0 for q,p,factor in zip(U,V,[al,al,1,de,de*de]))
ss=s.symbols('ss');assert s.expand(w*(t+u*ss)-u*(v+w*ss)-Delta)==0;assert s.expand(w*w*(ss*ss+x)-(w*ss-v)*(v+w*ss)-Kap)==0;assert s.expand((ss*ss+x).subs(ss,-t)-(t*t+x))==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite exactly two-point support,N2=<bc,d(b-c),d²>,U intersect aV=<ab,ac>.','conclusion':'The entire transverse axis flag is excluded.','full_polynomial_kernel_dimensions':[1,2,3,3,5,5,5],'coverage':'All six original graph coefficients; seven complete kernels with nonvanishing minors on every finite-support parameter range; the x=0 boundary is separately included.','limitations':['Independent audit and novelty search remain pending.','The balanced and parameterized square-free N2 flags,all N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full second-net transverse axis flag excluded')
