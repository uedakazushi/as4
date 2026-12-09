"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bc excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_double_axis_net_transverse_bc_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





modeldata=[]
def BC(t,u,v,x,y):return[a*b,a*c,c*c+t*a*a+u*a*d,d*d+v*a*a,b*c+x*a*a+y*a*d]
def add(name,p,point=2):modeldata.append(('D0_bc_'+name,BC(*p),[t],{t:point}))
add('A',(1,1,t,1,0))
add('B',(1,1,t,0,0))
for name,p in [('C',(0,1,1,0,0)),('D',(0,1,0,1,0)),('E',(0,1,1,1,0)),('F00',(1,0,0,0,0)),('F01',(1,0,0,0,1)),('F10',(1,0,1,0,0)),('F11',(1,0,1,0,1)),('G',(0,0,t,1,1)),('H',(0,0,1,0,1)),('I0',(0,0,0,1,0)),('I1',(0,0,1,1,0))]:add(name,p)
add('B0',(1,1,0,0,0))
add('G0',(0,0,0,1,1))

metadata={'D0_bc_A': (2, '1', '64 + 64*I'), 'D0_bc_B0': (5, '1', '1/2'), 'D0_bc_B': (5, '1', 'I*t**3/2'), 'D0_bc_C': (5, '1', '1/2'), 'D0_bc_D': (2, '1', '64 - 64*I'), 'D0_bc_E': (2, '1', '64 - 64*I'), 'D0_bc_F00': (5, '1', '-2'), 'D0_bc_F01': (2, '1', '-64 - 64*I'), 'D0_bc_F10': (5, '1', '-2*I'), 'D0_bc_F11': (2, '1', '-64 - 64*I'), 'D0_bc_G0': (5, '1', '-8'), 'D0_bc_G': (5, '1', '-4*I*t**3'), 'D0_bc_H': (5, '1', '-8'), 'D0_bc_I0': (5, '2', '-16'), 'D0_bc_I1': (5, '2', '-8*I')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==15
for name,(U,n,kd,md)in models.items():
 assert kd!=0 and md!=0
 if name not in ['D0_bc_B','D0_bc_G']:assert not kd.free_symbols and not md.free_symbols
 else:assert s.degree(md,t)==3 and s.expand(md.subs(t,0))==0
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
assert identity_count==0 and len(hzero)==15 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,X,A,B,C,D=s.symbols('t u v w x y X A B C D')
def BC(t,u,v,x,y):return[a*b,a*c,c*c+t*a*a+u*a*d,d*d+v*a*a,b*c+x*a*a+y*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*c,c*c+t*a*a+u*a*d,d*d+v*a*a+w*a*d,b*c+x*a*a+y*a*d],BC(t-u*w/2,u,v-w*w/4,x-y*w/2,y),{d:d-w*a/2})==1
assert space(BC(t,u,v,x,y),BC(t,u,v,x-X*t,y-X*u),{b:b+X*c})==1
space(BC(t,u,v,x,y),BC(A*A*t/C**2,A*D*u/C**2,A*A*v/D**2,A*A*x/(B*C),A*D*y/(B*C)),{a:A*a,b:B*b,c:C*c,d:D*d})
weights=[[2,0,-2,0],[1,0,-2,1],[2,0,0,-2],[2,-1,-1,0],[1,-1,-1,1]]
for ix in [(0,1,3),(1,2,3),(0,2,4),(3,4),(2,4),(2,3)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,b:0,c:0}))for f in BC(t,u,v,x,y)[2:]]==[t+u*d,d*d+v,x+y*d]
print('ALL_BC_GRAPH_ACTIONS_AND_WEIGHTS_PASS')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ab,ac>.','full_kernel_count':15,'all_H_zero_count':15,'normal_model_count':13,'conclusion':'Every graph coefficient and every parameter boundary is excluded.','limitations':['Other three square-free D0 flags,D1,R0,R1 and higher plane restriction dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the transverse bc flag of the one-point double-axis net is excluded')
