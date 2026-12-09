"""Exact all-parameter exclusion for scalar quarter one point double axis net mixed bcd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_double_axis_net_mixed_bcd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
def BCD(t,v,w,x,y):return[a*b,a*(c+d),c*c+t*a*a,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c]
def add(name,p):modeldata.append(('D0_bcd_'+name,BCD(*p),[t,v,x],{t:2,v:3,x:5}))
add('A',(t,v,1,x,1))
add('B',(t,v,1,1,0))
add('C',(t,v,1,0,0))
add('D',(1,v,0,x,1))
add('E',(1,v,0,1,0))
add('F',(1,v,0,0,0))
add('G',(0,1,0,x,1))
add('H',(0,1,0,1,0))
add('I',(0,1,0,0,0))
add('J0',(0,0,0,1,0))
add('J1',(0,0,0,1,1))
add('At',( -x*x,v,1,x,1))
add('Av',(t,t+x,1,x,1))
add('Ct0',(0,v,1,0,0))
modeldata.append(('D0_bcd_Cf',[a*b,a*(c+d),(v-1)*c*c+v*v*a*a,d*d+v*a*a+a*c,b*c],[v],{v:2}))
add('Dv1',(1,1,0,x,1))
add('DxI',(1,v,0,s.I,1))
add('DxmI',(1,v,0,-s.I,1))
add('E0',(1,0,0,1,0))
add('F0',(1,0,0,0,0))
add('G0',(0,1,0,0,1))
add('Atx0',(0,v,1,0,1))
modeldata.append(('D0_bcd_Avf',[a*b,a*(c+d),(x+1)*c*c-x*x*a*a,(x+1)*d*d+x*a*a+(x+1)*a*c,b*c+x*a*a+a*c],[x],{x:2}))
add('Dv1x0',(1,1,0,0,1))

metadata={'D0_bcd_A': (1, '1', '(-256 + 256*I)*(t + x**2)*(t - v + x)**2'), 'D0_bcd_At': (2, '-x', 'x**2*(-128 - 128*I)*(v + x**2 - x)**3'), 'D0_bcd_Atx0': (2, '1', 'v**3*(128 + 128*I)'), 'D0_bcd_Av': (3, '4', '(32 + 32*I)*(t + x**2)*(t*x + t + x**2)**2'), 'D0_bcd_Avf': (3, '-4*(x + 1)**2', '-64*x**9*(x + 1)**17'), 'D0_bcd_B': (1, '1', '-256 + 256*I'), 'D0_bcd_C': (5, '-t**2', '-2*I*t*(t*v - t - v**2)**3'), 'D0_bcd_Cf': (5, 'v**4*(v - 1)**2', '-2*v**11*(v - 1)**3'), 'D0_bcd_Ct0': (5, '1', '-2*v**6'), 'D0_bcd_D': (1, '1', '(-256 + 256*I)*(v - 1)**2*(x - I)*(x + I)'), 'D0_bcd_Dv1': (3, '1', 'x**2*(32 + 32*I)*(x**2 + 1)'), 'D0_bcd_Dv1x0': (3, '1', '-64 - 64*I'), 'D0_bcd_DxI': (2, '1', '(128 + 128*I)*(v - 1)**3'), 'D0_bcd_DxmI': (2, '1', '(128 + 128*I)*(v - 1)**3'), 'D0_bcd_E0': (3, '4', '-64'), 'D0_bcd_E': (3, '1', 'v**2*(32 + 32*I)'), 'D0_bcd_F0': (5, '1', '-2'), 'D0_bcd_F': (5, '1', '2*I*v**3*(v - 1)**3'), 'D0_bcd_G0': (2, '1', '128 + 128*I'), 'D0_bcd_G': (1, '1', 'x**2*(-256 + 256*I)'), 'D0_bcd_H': (3, '4', '32 + 32*I'), 'D0_bcd_I': (5, '1', '-2'), 'D0_bcd_J0': (3, '1', '-64 - 64*I'), 'D0_bcd_J1': (3, '1', '-64 - 64*I')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==24
identity_count=0;pf_counts={};hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t,v,x];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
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
assert identity_count==0 and len(hzero)==24 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,A,B,C=s.symbols('t u v w x y A B C')
def BCD(t,v,w,x,y):return[a*b,a*(c+d),c*c+t*a*a,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*b,a*(c+d),c*c+t*a*a+u*a*c,d*d+v*a*a+w*a*c,b*c+x*a*a+y*a*c],BCD(t-u*u/4,v+u*u/4-w*u/2,w-u,x-y*u/2,y),{c:c-u*a/2,d:d+u*a/2})==1
space(BCD(t,v,w,x,y),BCD(A*A*t/C**2,A*A*v/C**2,A*w/C,A*A*x/(B*C),A*y/B),{a:A*a,b:B*b,c:C*c,d:C*d})
weights=[[2,0,-2],[2,0,-2],[1,0,-1],[2,-1,-1],[1,-1,0]]
for ix in [(2,4),(2,3),(0,4),(0,3),(1,4),(1,3),(3,4)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,b:0,d:-c}))for f in BCD(t,v,w,x,y)[2:]]==[c*c+t,c*c+v+w*c,x+y*c]
print('ALL_BCD_GRAPH_ACTIONS_AND_TORUS_COVER_PASS')

# Rational parametrizations of the only nonlinear exceptional divisors.
cf=[a*b,a*(c+d),(v-1)*c*c+v*v*a*a,d*d+v*a*a+a*c,b*c]
space(BCD(v*v/(v-1),v,1,0,0),cf,{})
avf=[a*b,a*(c+d),(x+1)*c*c-x*x*a*a,(x+1)*d*d+x*a*a+(x+1)*a*c,b*c+x*a*a+a*c]
space(BCD(-x*x/(x+1),x/(x+1),1,x,1),avf,{})
assert s.cancel(((t-v)**2+t).subs(t,v*v/(v-1))-v**3/(v-1)**2)==0
assert s.cancel((t+x*x).subs(t,-x*x/(x+1))-x**3/(x+1))==0
# Distinguish minors' chart factors from genuine extra base points.
assert s.expand((t-v+x).subs(t,-x*x)+v+x*x-x)==0
assert s.expand((t*v-t-v*v).subs(v,1))==-1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ab,a(c+d)>.','normal_model_count':11,'full_kernel_count':24,'all_H_zero_count':24,'conclusion':'Every graph coefficient and every admissible rank boundary is excluded.','limitations':['Other D0 bd/cbd flags and D1,R0,R1,higher plane dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the mixed bcd flag of the one-point double-axis net is excluded')
