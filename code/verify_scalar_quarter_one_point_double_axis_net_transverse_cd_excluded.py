"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse cd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_double_axis_net_transverse_cd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
def CD(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*c+x*a*a+y*a*b]
def add(name,p,point=2):modeldata.append(('D0_cd_'+name,CD(*p),[t],{t:point}))
add('P',(0,1,1,t,1,0))
add('P0',(0,1,1,0,1,0))
for name,p in [('A0',(0,1,1,0,0,0)),('A1',(0,1,1,1,0,0)),('B0',(0,1,0,0,1,0)),('B1',(0,1,0,1,1,0)),('Q',(1,0,0,1,0,t)),('R0',(1,0,0,0,0,t)),('R1',(1,0,1,0,0,t)),('E0',(0,0,0,1,1,0)),('E1',(0,0,0,1,1,1)),('F',(0,0,1,0,0,1)),('H10',(0,0,1,0,0,0)),('H01',(0,0,0,0,1,0)),('H11',(0,0,1,0,1,0))]:add(name,p)

metadata={'D0_cd_A0': (3, '1', '-16'), 'D0_cd_A1': (3, '1', '16'), 'D0_cd_B0': (3, '1', '-32 + 32*I'), 'D0_cd_B1': (3, '1', '32 + 32*I'), 'D0_cd_E0': (5, '3', '12'), 'D0_cd_E1': (5, '1', '4*I'), 'D0_cd_F': (5, '1', '8'), 'D0_cd_H01': (7, '3', '6*I'), 'D0_cd_H10': (7, '1', '-1/2 - I/2'), 'D0_cd_H11': (7, '9', '3/4 - 3*I/4'), 'D0_cd_P0': (3, '2', '-32'), 'D0_cd_P': (3, '-2', '32*t'), 'D0_cd_Q': (4, '2*(t - 1)**2*(t + 1)**2', '4*I*(t - 1)*(t + 1)'), 'D0_cd_R0': (4, '(t - 1)*(t + 1)', '-16*t**4*(t - 1)*(t + 1)'), 'D0_cd_R1': (4, '(t - 1)*(t + 1)', '16*I*t**4*(t - 1)*(t + 1)')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==15
identity_count=0;pf_counts={};hzero=[];checked=[];geometric=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if name in ['D0_cd_H01','D0_cd_H11']:geometric.append(name);continue
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  local={'H'+str(j+1):H[j].as_expr()for j in range(6)};bases=[rr.from_expr(s.sympify(e,locals=local))for e in ident['bases']];targets=[rr.from_expr(s.sympify(m))*v**e for v,e,m in zip(bases,ident['exponents'],ident['multipliers'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',name,len(targets),flush=True)
 indices=[j+1 for j,h in enumerate(H)if h];ident=[i for i in proof['identities']if i['family']==name];assert len(ident)==1 and ident[0]['bases']==['H'+str(j)for j in indices]
 if name=='D0_cd_Q':
  # The factor t in one selected representation is harmless: t=0 is checked directly.
  subs0={t:0}; assert any(s.expand(p.as_expr().subs(subs0))-vv[3]**4==0 for p in P)
  assert all(s.expand(h.subs(subs0)).subs(vv[3],0)==0 for h in hs)
 # Every cleared multiplier is nonzero off t=0,+/-1. The geometric formulas below cover +/-1 and the R-families at zero.
 for ident in [j for j in proof['identities']if j['family']==name]:
  for m in ident['multipliers']:
   fac=s.Poly(s.sympify(m),t)
   for f,e in s.factor_list(fac.as_expr(),t)[1]:assert f in [t,t-1,t+1]
assert identity_count==11 and len(hzero)==10 and len(geometric)==2 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,X,L,A,B,C,D=s.symbols('t u v w x y X L A B C D')
def CD(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*c+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space(CD(t,u,v,w,x,y),CD(t,u,v,w,x-X*t,y-X*u),{b:b+X*c})==1
assert space(CD(t,u,v,w,x,y),CD(t+L*u,u,v+L*w,w,x+L*y,y),{b:b+L*a})==1
space(CD(t,u,v,w,x,y),CD(A*A*t/C**2,A*B*u/C**2,A*A*v/D**2,A*B*w/D**2,A*A*x/(B*C),A*y/C),{a:A*a,b:B*b,c:C*c,d:D*d})
weights=[[2,0,-2,0],[1,1,-2,0],[2,0,0,-2],[1,1,0,-2],[2,-1,-1,0],[1,0,-1,0]]
for ix in [(1,2,4),(1,2,3),(1,4,3),(0,3),(0,2),(3,4,5),(2,5),(2,4)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert s.Matrix(weights[0])==2*s.Matrix(weights[5])
# Off-plane equations a=1 force c=d=0, hence T+bB=0.
assert [s.expand(f.subs({a:1,c:0,d:0}))for f in CD(t,u,v,w,x,y)[2:]]==[t+u*b,v+w*b,x+y*b]
# Geometric changes at all factors omitted from the rational full-kernel charts.
fat=[a*a,a*d,d*d]
curv=[a*a,a*d,d*d+a*b]
for name,tt,vv,xx in [('R0',1,0,0),('R1',1,1,0),('H01',0,0,1),('H11',0,1,1)]:
 U=CD(tt,0,vv,0,xx,0);polys=[s.expand(f.subs(c,0))for f in U];P=s.Matrix.hstack(*map(tensor_quad,polys));Q=s.Matrix.hstack(*map(tensor_quad,fat));assert P.rank()==3 and Q.row_join(P).rank()==3
for k in [-1,1]:
 for ww in [0,1]:
  for vv in ([0,1]if ww==0 else[0]):
   U=CD(1,0,vv,ww,0,k);polys=[s.expand(f.subs(c,-k*a))for f in U];P=s.Matrix.hstack(*map(tensor_quad,polys));Q=s.Matrix.hstack(*map(tensor_quad,curv if ww else fat));assert P.rank()==3 and Q.row_join(P).rank()==3
print('ALL_CD_ACTIONS_WEIGHTS_AND_BOUNDARY_REDUCTIONS_PASS')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,square-free flag U cap aV=<ac,ad>.','full_kernel_count':15,'all_H_zero_count':10,'membership_identity_count':11,'geometric_kernel_cases':2,'boundary_reductions':'P0 full kernel;Q at0 direct fourth-power Pfaffian;Q at+/-1 toC;R at0,+/-1 and H01,H11 toF.','conclusion':'All graph coefficients and every boundary are excluded.','limitations':['Other four square-free D0 flags,D1,R0,R1 and higher plane restriction dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the transverse cd flag of the one-point double-axis net is excluded')
