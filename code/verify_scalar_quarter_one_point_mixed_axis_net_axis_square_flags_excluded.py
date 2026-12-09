"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_axis_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
def C(u,v,w):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*(c+d)]
modeldata=[('D1_sq_C0',C(1,0,t)),('D1_sq_C1',C(1,1,t)),('D1_sq_C010',C(0,0,1)),('D1_sq_C011',C(0,1,1)),('D1_sq_C000',C(0,0,0)),('D1_sq_C001',C(0,1,0))]
for e in range(2):
 for w in range(2):modeldata.append(('D1_sq_C'+str(e)+'t'+str(w),C(1,e,w)))
metadata={'D1_sq_C0': (3, '6', 't*(-512 + 512*I)*(t - 1)'), 'D1_sq_C1': (3, '6', 't*(128 - 128*I)*(t - 1)'), 'D1_sq_C010': (3, '1', '1024*I'), 'D1_sq_C011': (3, '6', '-256 + 256*I'), 'D1_sq_C000': (4, '1', '-512'), 'D1_sq_C001': (4, '12', '128*I'), 'D1_sq_C0t0': (3, '6', '-512'), 'D1_sq_C0t1': (4, '6', '1024'), 'D1_sq_C1t0': (3, '6', '256*I'), 'D1_sq_C1t1': (4, '12', '64*I')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==10
identity_count=0;pf_counts={};hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  local={'H'+str(j+1):H[j].as_expr()for j in range(6)};bases=[rr.from_expr(s.sympify(e,locals=local))for e in ident['bases']];targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',name,len(targets),flush=True)
 indices=[j+1 for j,h in enumerate(H)if h];ident=[i for i in proof['identities']if i['family']==name];assert len(ident)==1 and ident[0]['bases']==['H'+str(j)for j in indices]
assert identity_count==12 and len(hzero)==6 and set(checked)==set(models)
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

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square flag ell=c or ell=d.','normal_model_count':6,'full_kernel_count':10,'all_H_zero_count':6,'membership_identity_count':12,'conclusion':'Both square-axis flags,all graph coefficients and every boundary,are excluded.','limitations':['Other ell=c+kd square flags and square-free flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: both square-axis flags of the mixed-axis net are excluded')
