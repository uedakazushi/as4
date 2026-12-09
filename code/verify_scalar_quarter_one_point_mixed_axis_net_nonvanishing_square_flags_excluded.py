"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_nonvanishing_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
def V(qq,tt,uu,vv,ww,xx,yy):return[a*(c-qq*b),a*d,b*c+tt*a*a+uu*a*b,d*(b-c)+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def G(qq,tt,vv,ww,xx,yy):return V(qq,tt,0,vv,ww,xx,yy)
def G0(tt,uu,vv,ww,xx,yy):return V(0,tt,uu,vv,ww,xx,yy)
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
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=ordered_det(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





def ordered_det(B,pars):
 dom=s.QQ_I.poly_ring(*pars);mat=DomainMatrix.from_Matrix(B).convert_to(dom).to_list();fac=dom.one;n=len(mat)
 while n and mat[0][0]and mat[0][0].is_ground:
  p=mat[0][0];fac*=p;inv=dom.exquo(dom.one,p);top=mat[0];mat=[[mat[i][j]-mat[i][0]*inv*top[j]if mat[i][0]and top[j]else mat[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 if n<=4:
  from itertools import permutations
  val=dom.zero
  for perm in permutations(range(n)):
   term=dom.one
   for i,j in enumerate(perm):term*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*term
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)
def B(ell,v,w,z):return[a*a,a*ell,c*c+v*a*d,d*d+w*a*c,b*(c+d)+z*a*d]
modeldata=[]
for e in range(2):
 for tag,v,w in [('',1,t),('01',0,1),('00',0,0)]:modeldata.append(('D1_sq_B'+tag+str(e),B(b,v,w,e)))
z=s.Symbol('z');modeldata += [('D1_sq_E',B(b+c+d,1,t,z)),('D1_sq_E0',B(b+c+d,0,1,z)),('D1_sq_E001',B(b+c+d,0,0,1)),('D1_sq_E000',B(b+c+d,0,0,0)),('D1_sq_E_z0',B(b+c+d,1,t,0)),('D1_sq_E0_z0',B(b+c+d,0,1,0))]
metadata={'D1_sq_B0': (5, '8', '-256*I'), 'D1_sq_B1': (3, '1', '384*I'), 'D1_sq_B010': (5, '4', '256'), 'D1_sq_B011': (3, '1', '-384*I'), 'D1_sq_B000': (5, '1', '256'), 'D1_sq_B001': (3, '1', '-256'), 'D1_sq_E': (1, '1', 'z*(-8192 - 8192*I)'), 'D1_sq_E0': (1, '1', 'z*(8192 + 8192*I)'), 'D1_sq_E001': (1, '1', '-16384 - 16384*I'), 'D1_sq_E000': (2, '1', '-4096 - 4096*I'), 'D1_sq_E_z0': (2, '2', '-4096 - 4096*I'), 'D1_sq_E0_z0': (2, '4', '4096 - 4096*I')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==12
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t,z];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 zz=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(zz),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==12 and set(checked)==set(models)
a,b,c,d=Y;k,u,v,w,x,y,z,A,B,C,X=s.symbols('k u v w x y z A B C X')
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,Q.cols);assert s.cancel(T.det())!=0;return s.factor(T.det())
P=[c*c,d*d,b*(c+d)];space(P,P,{b:B*b+X*(c-d),c:C*c,d:C*d});space(P,P,{c:d,d:c})
def full(k,u,v,w,x,y,z):return[a*a,a*(c+k*d),c*c+u*a*b+v*a*d,d*d+w*a*b+x*a*d,b*(c+d)+y*a*b+z*a*d]
def LL(k,u,w,y):return[a*a,a*(c+k*d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b]
def CC(u,v,w):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*(c+d)]
def KK(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
assert space(full(k,u,v,w,x,y,z),LL(k,u,w,y+v/(2*k)-x/2),{c:c+v*a/(2*k),d:d-x*a/2,b:b-z*a/(1-k)})==1
assert space(full(0,u,v,w,x,y,z),CC(u,v,w),{c:c+(-y+x/2)*a,d:d-x*a/2,b:b-z*a})==1
assert space(full(1,u,v,w,x,y,z),KK(u,w,y+(v-x)/2,z),{c:c+v*a/2,d:d-x*a/2})==1
def BF(ell,u,v,w,x,y,z):return[a*a,a*ell,c*c+u*a*c+v*a*d,d*d+w*a*c+x*a*d,b*(c+d)+y*a*c+z*a*d]
def BB(ell,v,w,z):return[a*a,a*ell,c*c+v*a*d,d*d+w*a*c,b*(c+d)+z*a*d]
assert space(BF(b,u,v,w,x,y,z),BB(b,v,w,z-y),{c:c-u*a/2,d:d-x*a/2,b:b-y*a})==1
assert space(BF(b+c+d,u,v,w,x,y,z),BB(b+c+d,v,w,z-y),{c:c-u*a/2,d:d-x*a/2,b:b-(y+(u+x)/2)*a})==1
space(LL(k,u,w,y),LL(k,A*B*u/C**2,A*B*w/C**2,A*y/C),{a:A*a,b:B*b,c:C*c,d:C*d})
space(CC(u,v,w),CC(A*B*u/C**2,A*v/C,A*B*w/C**2),{a:A*a,b:B*b,c:C*c,d:C*d})
space(KK(u,w,y,z),KK(A*B*u/C**2,A*B*w/C**2,A*y/C,A*z/B),{a:A*a,b:B*b,c:C*c,d:C*d})
space(BB(b,v,w,z),BB(b,A*v/C,A*w/C,A*z/B),{a:A*a,b:B*b,c:C*c,d:C*d})
space(BB(b+c+d,v,w,z),BB(b+c+d,A*v/C,A*w/C,A*z/C),{a:A*a,b:C*b,c:C*c,d:C*d})
weights=[[1,1,-2],[1,0,-1],[1,-1,0]]
for i,j in [(0,1),(0,2),(1,2)]:assert s.Matrix([weights[i],weights[j]]).rank()==2

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square-containing flag whose other factor ell is nonzero at the plane support point.','normal_model_count':10,'full_kernel_count':12,'all_H_zero_count':12,'conclusion':'Both flag orbits ell=b,b+c+d,all graph coefficients and every boundary,are excluded.','limitations':['The square flags ell=c+kd and all square-free flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: both support-nonvanishing square flags of the mixed-axis net are excluded')
