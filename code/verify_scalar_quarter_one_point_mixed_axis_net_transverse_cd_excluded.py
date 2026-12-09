"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_transverse_cd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
from verify_scalar_large_commutators import INDEX,WORDS
k=s.Symbol('k');perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phinv[j]*phinv[l]for j,l in ij])
def constraint_minor(M,rec,pars,expected,n):
 if 'real_constraint_rows'in rec:
  Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));RR=((Mp+bar)/2).applyfunc(s.expand);assert(Mp-RR+s.I*RR[perm,:]).applyfunc(s.expand)==s.zeros(256,55);rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==55-n;val=ordered_det(RR[rows,cols],pars);assert s.expand(val-expected)==0
 else:minor(M,rec,pars,expected,n)
p0,q0=s.symbols('p0 q0')
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*(c+d)+x*a*a+y*a*b]
modeldata=[('D1_cd_A_global',V(1,p0,1,p0+1,q0,0)),('D1_cd_B',V(0,p0,0,p0+1,1,0)),('D1_cd_B0',V(0,0,0,1,1,0)),('D1_cd_Bm1',V(0,-1,0,0,1,0))]
metadata={'D1_cd_A_global': (3, '1', '1/8192'), 'D1_cd_B': (3, 'p0*(p0 + 1)', '-p0*(p0 + 1)/8192'), 'D1_cd_B0': (3, '1', '1/32768'), 'D1_cd_Bm1': (3, '1', '1/131072')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==4
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[p0,q0];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;constraint_minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==4 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,X,L,A,B,C=s.symbols('t u v w x y X L A B C')
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*(c+d)+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space(V(t,u,v,w,x,y),V(t,u,v,w,x+X*(v-t),y+X*(w-u)),{b:b+X*(c-d)})==1
assert space(V(t,u,v,w,x,y),V(t+L*u,u,v+L*w,w,x+L*y,y),{b:b+L*a})==1
space(V(t,u,v,w,x,y),V(A*A*t/C**2,A*B*u/C**2,A*A*v/C**2,A*B*w/C**2,A*A*x/(B*C),A*y/C),{a:A*a,b:B*b,c:C*c,d:C*d})
D=v-t;E=w-u;afterX=[t,u,v,w,x-y*D/E,0];afterXL=[t-D*u/E,u,v-D*w/E,w,x-y*D/E,0];assert s.cancel(afterXL[2]-afterXL[0])==0
# E=0,D!=0,u!=0:first L=-t/u then X=-(x-t*y/u)/D.
assert space(V(t,u,v,u,x,y),V(0,u,v-t,u,0,y),{b:b-t*a/u-(x-t*y/u)*(c-d)/(v-t)})==1
# E=D=0,u!=0.
assert space(V(t,u,t,u,x,y),V(0,u,0,u,x-t*y/u,y),{b:b-t*a/u})==1
# E=D=u=0,y!=0.
assert space(V(t,0,t,0,x,y),V(t,0,t,0,0,y),{b:b-x*a/y})==1
weights=[[1,1],[2,0],[2,-1],[1,0]] # E or u,t or D,x,y in A/C,B/C coordinates.
for pair in [(0,1),(0,2),(1,2)]:assert s.Matrix([weights[j]for j in pair]).rank()==2
assert [s.expand(f.subs({a:1,c:0,d:0}))for f in V(t,u,v,w,x,y)[2:]]==[t+u*b,v+w*b,x+y*b]
print('CD_FLAG_ACTIONS_NORMALIZATION_AND_NINE_MODEL_COVER_PASS')
a,b,c,d=Y;p0,q0=s.symbols('p0 q0')
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*(c+d)+x*a*a+y*a*b]
def restriction(U,change,target):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(change,simultaneous=True)))for f in U]);Q=s.Matrix.hstack(*map(tensor_quad,target));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);return T
for name,U,Q in [('C',V(0,1,1,1,0,q0),[a*a,a*c,c*c+a*b]),('D',V(p0,0,p0+1,0,0,q0),[a*a,a*c,c*c])]:
 T=restriction(U,{d:-c-q0*a},Q);m1=s.expand(T[:,[0,1,2]].det());m2=s.expand(T[:,[0,2,3]].det());assert m1==q0 and m2==q0*q0+1 and s.expand(m2-q0*m1)==1;print('ALL_PARAMETER_PLANE_REDUCTION_PASS',name)
T=restriction(V(0,1,0,1,1,q0),{d:-c-q0*a},[a*a,a*c,c*c+a*b]);assert T[:,[4,0,2]].det()==1
T=restriction(V(1,0,1,0,0,q0),{d:-c-q0*a},[a*a,a*c,c*c]);assert s.expand(T[:,[0,1,2]].det())==q0
T=restriction(V(1,0,1,0,0,0),{d:-c},[a*c,c*c+a*a]);assert T[:,[0,2]].det()==1
for U in [V(1,0,1,0,1,0),V(0,0,0,0,1,0)]:
 T=restriction(U,{d:-c},[a*a,a*c,c*c]);assert T[:,[4,0,2]].det()==1
print('CD_C_D_E_F_G_H_GEOMETRIC_REDUCTIONS_PASS')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D1 plane net,U cap aV=<ac,ad>.','normal_model_count':9,'new_full_kernel_charts':4,'all_H_zero_count':4,'conclusion':'All graph coefficients and every boundary of the square-free cd flag are excluded.','geometric_reductions':['C,E tocurvilinear C net','D,F(nonzero),G1,H tofat F net','F(0)=G0 toplane pencil'],'limitations':['The other square-free D1 flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the square-free transverse cd flag of the mixed-axis net is excluded')
