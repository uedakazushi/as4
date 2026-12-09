"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_curvilinear_net_transverse_cd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=detpoly(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





def graph(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,c*d+v*a*a+w*a*b,b*c+d*d+x*a*a+y*a*b]
models={'C_cd_B1T2':(graph(0,1,1,0,0,0),4,2,-4*s.I),'C_cd_B1T3':(graph(0,1,0,0,1,0),5,2,(-1-s.I)/2),'C_cd_B2T1':(graph(1,0,0,1,0,0),7,3,-3*s.I/32),'C_cd_B2T3':(graph(0,0,0,1,1,0),7,1,s.Rational(1,4))};assert len(proof['families'])==4;identity_count=0;pf_counts={};hzero=[];checked=[]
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
 if name=='C_cd_B2T1':
  sub={vv[2]:0,vv[4]:0,vv[6]:0,vv[5]:-2*vv[1]};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs]
  assert hh==[0,-36*vv[1]*vv[3]**2,0,0,0,0]
  assert all(FF[k,j]==0 for j in [3,5]for k in range(16)if k not in [2,8])
  assert s.expand(FF[[2,8],[3,5]].det()-8*s.I*vv[3]**2)==0
 elif name=='C_cd_B1T2':assert hs==[0,vv[1]**2*vv[3],-vv[1]**2*vv[2],0,0,0]
 else:assert name=='C_cd_B2T3'
assert identity_count==17 and len(hzero)==1 and set(checked)==set(models)
# Universal graph action, including every coefficient and the constant B=0 cases.
u,v,w,x,y,X,L,M,r,A,C,D=s.symbols('u v w x y X L M r A C D')
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[2,3,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space(graph(t,u,v,w,x,y),graph(t,u,v-X*t,w-X*u,x-L*v+(L*X-M)*t,y-L*w+(L*X-M)*u),{c:c,d:d+X*c,b:b+(L-2*X)*d+(M-X*X)*c})==1
assert space(graph(t,u,v,w,x,y),graph(t+r*u,u,v+r*w,w,x+r*y,y),{b:b+r*a})==1
space(graph(t,u,v,w,x,y),graph(A*A*t/C**2,A*D*D*u/C**3,A*A*v/(C*D),A*D*w/C**2,A*A*x/D**2,A*y/C),{a:A*a,c:C*c,d:D*d,b:D*D*b/C})
TT=s.Matrix([t,v,x]);BB=s.Matrix([u,w,y]);R=s.Matrix([[1,0,0],[-X,1,0],[L*X-M,-L,1]])
def norm(ch):return (R*(TT+r*BB)).subs(ch,simultaneous=True).applyfunc(s.cancel),(R*BB).subs(ch,simultaneous=True).applyfunc(s.cancel)
nt,nb=norm({X:w/u,M:y/u,r:-t/u});assert nb==s.Matrix([u,0,0]);assert nt==s.Matrix([0,v-t*w/u,x-t*y/u-L*(v-t*w/u)]).applyfunc(s.cancel)
nt,nb=norm({u:0,X:0,L:y/w,M:(x-y*v/w)/t,r:-v/w});assert nt==s.Matrix([t,0,0]) and nb==s.Matrix([0,w,0])
nt,nb=norm({u:0,t:0,X:0,L:y/w,M:0,r:-v/w});assert nt==s.Matrix([0,0,x-y*v/w]).applyfunc(s.cancel) and nb==s.Matrix([0,w,0])
nt,nb=norm({u:0,w:0,X:v/t,L:0,M:0,r:-x/y});assert nt==s.Matrix([t,0,0]) and nb==s.Matrix([0,0,y])
nt,nb=norm({u:0,w:0,t:0,X:0,L:0,M:0,r:-x/y});assert nt==s.Matrix([0,v,0]) and nb==s.Matrix([0,0,y])
weightsT=[[2,-2,0],[2,-1,-1],[2,0,-2]];weightsB=[[1,-3,2],[1,-2,1],[1,-1,0]]
for i,j in [(0,1),(0,2),(1,0),(1,2),(2,1)]:assert s.Matrix([weightsB[i],weightsT[j]]).rank()==2
assert s.Matrix(weightsT[0])==2*s.Matrix(weightsB[2]) # the invariant t/y^2 is retained.
# B=0: the first nonzero coordinate of T determines its three unipotent orbits.
nt,nb=norm({u:0,w:0,y:0,X:v/t,L:0,M:x/t,r:0});assert nt==s.Matrix([t,0,0]) and nb==s.zeros(3,1)
nt,nb=norm({u:0,w:0,y:0,t:0,X:0,L:x/v,M:0,r:0});assert nt==s.Matrix([0,v,0]) and nb==s.zeros(3,1)
# One-support condition: on a!=0, ac=ad=0 gives c=d=0 and the equations T+(b/a)B=0.
for f,expected in zip(graph(t,u,v,w,x,y)[2:],[t+u*b,v+w*b,x+y*b]):assert s.expand(f.subs({a:1,c:0,d:0})-expected)==0
# The geometric alternatives require no tensor-rank specialization.
for U,vs,Q in [(graph(1,0,0,0,0,0),[a,d],[a*a,a*d,d*d]),(graph(0,0,1,0,0,0),[a,d],[a*a,a*d,d*d]),(graph(0,0,1,0,0,1),[a,b,d],[a*a,a*d,a*b+d*d])]:
 res=[s.expand(f.subs(c,0))for f in U];P=s.Matrix.hstack(*map(tensor_quad,res));R0=s.Matrix.hstack(*map(tensor_quad,Q));assert P.rank()==3 and R0.row_join(P).rank()==3
 # First two are fat nets. The last has c^2 in U, so theorem350 applies in the c-plane.
Z=s.Matrix.hstack(*map(tensor_quad,graph(0,0,0,0,1,0)));F0=s.Matrix.hstack(*map(tensor_quad,[a*c,c*c,c*d]));assert F0.rank()==3 and Z.row_join(F0).rank()==5
# Parameter family: choose L^2=t!=0 with L!=1 (one of the two roots always works).
U=graph(L*L,0,0,0,0,1);ell=c+L*a
assert s.expand(ell*ell-(U[2]+2*L*U[0]))==0
res=[s.expand(f.subs(c,-L*a))for f in U];Q=[a*a,a*d,(1-L)*a*b+d*d]
assert all(s.expand(e-f)==0 for e,f in zip(res,[-L*a*a,a*d,2*L*L*a*a,-L*a*d,(1-L)*a*b+d*d]))
# This has rank three for every L!=0, and is C after scaling b by 1-L.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support curvilinear plane net and transverse flag U cap aV=<ac,ad>.','conclusion':'Every graph coefficient is excluded.','full_kernel_count':4,'membership_identity_count':17,'normal_form_count':9,'parameter_family_count':1,'uniform_geometric_reduction_count':5,'coverage':'All rank-two pairs (T,B),all B=0 admissible pairs,and the entire invariant family t!=0 without exceptional exclusions.','limitations':['The other two square-free flags of this net remain unresolved.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the transverse cd flag of the one-support curvilinear plane net is excluded')
