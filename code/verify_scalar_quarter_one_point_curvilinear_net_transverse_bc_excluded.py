"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





def BC(t,u,v,w,x):return[a*b,a*c,c*c+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a]
models={'BC_G':(BC(0,1,1,0,t),4,81,-18*s.I),'BC_H':(BC(0,1,0,0,1),4,4,-8*s.I),'BC_J':(BC(t,0,0,1,0),4,6*(t-1)**2,-12*s.I*t**3*(t-1)**2),'BC_K':(BC(1,0,0,0,0),4,4,-8*s.I),'BC_L0':(BC(1,0,0,1,0),4,6,-48*s.I),'BC_L1':(BC(1,0,1,1,0),4,12,-48),'BC_M':(BC(0,0,0,1,1),5,1,4*s.I),'BC_N':(BC(0,0,1,0,0),5,3,12)};assert len(proof['families'])==8;identity_count=0;pf_counts={};hzero=[];checked=[]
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
assert identity_count==29 and len(hzero)==2 and set(checked)==set(models)
t,u,v,w,x,y,X,Z,A,C,D=s.symbols('t u v w x y X Z A C D')
def BC(t,u,v,w,x):return[a*b,a*c,c*c+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=[1,2,10,11,6];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*c,c*c+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a+y*a*d],BC(t-u*y/2,u,v-w*y/2,w,x-y*y/4),{d:d-y*a/2})==1
h=u*(X*X-Z)-2*X*w;new=[t-u*h/2,u,v-X*t-(w-X*u)*h/2,w-X*u,x-2*X*v+(X*X-Z)*t-h*h/4]
# Compose the plane change, then d -> d-h*a/2 in every resulting expression.
assert space(BC(t,u,v,w,x),BC(*new),{c:c,d:d+X*c-h*a/2,b:b+Z*c})==1
space(BC(t,u,v,w,x),BC(A*A*t/C**2,A*D*u/C**2,A*A*v/(C*D),A*w/C,A*A*x/D**2),{a:A*a,c:C*c,d:D*d,b:D*D*b/C})

sub={X:w/u,Z:-(w*w+2*t)/(u*u)};expected=[0,u,v-w*t/u,0,x-2*w*v/u+(2*w*w*t+t*t)/(u*u)];assert all(s.cancel(s.sympify(e).subs(sub,simultaneous=True)-f)==0 for e,f in zip(new,expected));
# All remaining branches of the unipotent normalization.
base0=[s.expand(e.subs(u,0))for e in new]
assert all(s.expand(e-f)==0 for e,f in zip(base0,[t,0,v+X*(w*w-t),w,x-2*X*v+X*X*(t-w*w)-Z*t]))
# t!=0 and w^2!=t: kill v, then x using Z.
xx=-v/(w*w-t);zz=s.cancel((x-2*xx*v+xx*xx*(t-w*w))/t)
assert all(s.cancel(e.subs({X:xx,Z:zz},simultaneous=True)-f)==0 for e,f in zip(base0,[t,0,0,w,0]))
# t=w^2!=0: v is unchanged; Z removes x, leaving v=0 or v=1 after scaling.
assert s.expand(base0[2].subs(t,w*w)-v)==0
assert s.cancel(base0[4].subs({t:w*w,X:0,Z:x/(w*w)},simultaneous=True))==0
# t=0,w!=0: kill v; the last coefficient is x+v^2/w^2.
assert all(s.cancel(e.subs({t:0,X:-v/(w*w)},simultaneous=True)-f)==0 for e,f in zip(base0,[0,0,0,w,x+v*v/(w*w)]))
# t=w=0,v!=0: kill x.
assert all(s.cancel(e.subs({t:0,w:0,X:x/(2*v)},simultaneous=True)-f)==0 for e,f in zip(base0,[0,0,v,0,0]))
weights={'u':[1,-2,1],'v':[2,-1,-1],'w':[1,-1,0],'x':[2,0,-2],'t':[2,-2,0]}
for pair in [('u','v'),('u','x'),('w','v'),('w','x')]:assert s.Matrix([weights[e]for e in pair]).rank()==2
assert s.Matrix(weights['t'])==2*s.Matrix(weights['w'])
# Exact off-plane base-point equations. The stated omissions are geometric, not assumptions on a tensor kernel.
res=[s.expand(f.subs({a:1,b:0,c:0}))for f in BC(t,u,v,w,x)[2:]];assert res==[d*u+t,d*w+v,d*d+x]
assert [e.subs({t:0,w:0})for e in res]==[d*u,v,d*d+x]
# u!=0,t=w=0 has an extra point iff v=x=0; u=t=0,w!=0,v=0 iff x=0.
# u=t=w=v=0 always has an extra point, since d^2+x has a root over the algebraically closed field.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support curvilinear plane net with U cap aV=<ab,ac>.','conclusion':'All graph coefficients and every parameter boundary are excluded.','normal_form_count':8,'full_kernel_count':8,'membership_identity_count':29,'all_H_zero_count':2,'parameter_families':['G(t),all t','J(t),t!=0,1;the t=1 strata are L0,L1 and t=0 is covered or geometrically inadmissible.'],'limitations':['The last square-free bd flag remains unresolved.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the transverse bc flag of the one-support curvilinear plane net is excluded')
