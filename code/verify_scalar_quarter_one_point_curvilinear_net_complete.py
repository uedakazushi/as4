"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_curvilinear_net_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,c*d+v*a*a+w*a*c,b*c+d*d+x*a*a+y*a*c]
models={
'BD_A':(BD(t,1,1,x,0),[t,x],4,-81*x*(t+1)**5,-18*s.I*x*(t+1)**2),
'BD_B':(BD(1,0,1,x,0),[x],4,-9*x,-18*s.I*x),
'BD_C':(BD(0,0,1,x,0),[x],4,3*(x-1),-24*x**3*(x-1)),
'BD_D':(BD(t,1,0,0,1),[t],4,27,18*s.I),
'BD_E0':(BD(0,1,0,0,0),[t],4,6,12*s.I),'BD_E1':(BD(1,1,0,0,0),[t],4,6,12*s.I),
'BD_F':(BD(t,0,0,1,1),[t],5,2*t,(-2-2*s.I)*t*t*(t+1)**2),
'BD_G':(BD(1,0,0,0,1),[t],5,2,4),
'BD_H0':(BD(0,0,0,1,0),[t],5,2,4*s.I),'BD_H1':(BD(1,0,0,1,0),[t],5,2,-2-2*s.I),
'BD_A_x0':(BD(t,1,1,0,0),[t],4,6,12*s.I*(t+1)**3),
'BD_A_tm1':(BD(-1,1,1,x,0),[x],4,-12,48*s.I*x**3),
'BD_B_x0':(BD(1,0,1,0,0),[t],4,6,12*s.I),
'BD_C_x1':(BD(0,0,1,1,0),[t],4,6,48*s.I),
'BD_F_t0':(BD(0,0,0,1,1),[t],5,2,4*s.I)
};assert len(proof['families'])==15;identity_count=0;pf_counts={};hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,pars,n,kdet,mdet=models[tail];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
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
assert identity_count==47 and len(hzero)==5 and set(checked)==set(models)
t,u,v,w,x,y,L,A,C,D,r,ss=s.symbols('t u v w x y L A C D r ss')
def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,c*d+v*a*a+w*a*c,b*c+d*d+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[1,3,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*d,c*c+t*a*a+u*a*c,c*d+v*a*a+w*a*c,b*c+d*d+x*a*a+y*a*c],BD(t-u*u/4,v-w*u/2,w,x-y*u/2,y),{c:c-u*a/2})==1
assert space(BD(t,v,w,x,y),BD(t,v,w,x-L*v,y-L*w),{b:b+L*d})==1
space(BD(t,v,w,x,y),BD(A*A*t/C**2,A*A*v/(C*D),A*w/D,A*A*x/D**2,A*C*y/D**2),{a:A*a,c:C*c,d:D*d,b:D*D*b/C})

# Effective torus variables r=A/C,ss=C/D.
weights=[r*r*t,r*r*ss*v,r*ss*w,r*r*ss*ss*x,r*ss*ss*y]
canon=[t,v,w,x-y*v/w,0];scaled=[r*r*canon[0],r*r*ss*canon[1],r*ss*canon[2],r*r*ss*ss*canon[3],0]
expected=[t*w*w/(v*v),1,1,(x-y*v/w)/(w*w),0]
assert all(s.cancel(s.sympify(e).subs({r:w/v,ss:v/(w*w)},simultaneous=True)-f)==0 for e,f in zip(scaled,expected))

# Independent torus weights prove the remaining normalizations over the algebraically closed field.
wt={'t':[2,0],'v':[2,1],'w':[1,1],'x':[2,2],'y':[1,2]}
for pair in [('w','t'),('v','y'),('v','t'),('x','y'),('t','y'),('t','x')]:assert s.Matrix([wt[z]for z in pair]).rank()==2
assert s.Matrix(wt['x'])==2*s.Matrix(wt['w'])
# w=0,v!=0: b shear kills x; if y!=0 normalize v=y=1, else v=1,t=0 or1.
assert s.expand((x-L*v).subs(L,x/v))==0
assert s.expand((y-L*w).subs(w,0)-y)==0
# w=v=0,x*y!=0: r=y/x, ss^2=x/y^2 normalizes x=y=1 and sends t to t*y^2/x^2.
assert s.cancel((r*r*ss*ss*x).subs(r,y/x).subs(ss*ss,x/(y*y))-1)==0
assert s.cancel((r*ss*ss*y).subs(r,y/x).subs(ss*ss,x/(y*y))-1)==0
# Exact off-plane base equations with a=1,b=d=0.
res=[s.expand(f.subs({a:1,b:0,d:0}))for f in BD(t,v,w,x,y)[2:]];assert res==[c*c+t,c*w+v,c*y+x]
# For w=1,y=0, eliminate c=-v: additional support iff t+v^2=x=0.
assert [s.expand(e.subs({w:1,y:0,c:-v},simultaneous=True))for e in res]==[t+v*v,0,x]
# For w=v=0,y!=0, c=-x/y gives x^2+t*y^2=0. With y=0,x!=0 there is none.
assert s.cancel(res[0].subs(c,-x/y)*y*y-(x*x+t*y*y))==0
# Explicit open covers for every kernel minor: A uses x(t+1)!=0 or x=0,t+1!=0 or t=-1,x!=0;
# B uses x!=0 or x=0; C uses x!=0,1 or x=1; F uses t!=0,-1 or t=0.
# The omitted A(-1,0),C(0),F(-1) have extra support, as the above equations certify.
for vals,root in [({t:-1,v:1,w:1,x:0,y:0},-1),({t:0,v:0,w:1,x:0,y:0},0),({t:-1,v:0,w:0,x:1,y:1},-1)]:
 assert all(s.expand(e.subs(vals).subs(c,root))==0 for e in res)
# The three square-free plane flags are exhaustive under the C-net stabilizer.
# If W contains c, its other generator is rb+td modulo c: r!=0 gives <b,c>, otherwise <c,d>.
# If W does not contain c, write it as <b+rc,d+sc>; b->b-rc,d->d-sc sends it to <b,d>.
r0,s0=s.symbols('r0 s0');P=[c*c,c*d,b*c+d*d]
for change in [{b:b-r0*d},{b:b-r0*c,d:d-s0*c}]:
 Q=s.Matrix.hstack(*map(tensor_quad,P));R=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(change,simultaneous=True)))for f in P]);rows=list(Q.T.rref()[1]);T=Q[rows,:].inv()*R[rows,:];assert(Q*T-R).applyfunc(s.expand)==s.zeros(16,3)and s.expand(T.det())==1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support curvilinear plane net;the last flag U cap aV=<ab,ad> and the full-net corollary.','conclusion':'All six flags and all lifts of the curvilinear plane net are excluded,using the preceding three flag theorems.','normal_form_count':10,'full_kernel_count':15,'membership_identity_count':47,'all_H_zero_count':5,'coverage':'A two-parameter family,four further one-parameter families,all constant cases and five recomputed boundaries;all admissible support values.','limitations':['The four other one-support plane nets D0,D1,R0,R1 and higher plane restriction dimensions remain incomplete.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the last bd flag and the complete one-support curvilinear plane-net stratum are excluded')
