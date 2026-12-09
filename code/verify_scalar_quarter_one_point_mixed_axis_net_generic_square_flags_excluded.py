"""Exact all-parameter exclusion for scalar quarter one point double axis net transverse bd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_mixed_axis_net_generic_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
def L(k,u,w,y):return[a*a,a*(c+k*d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b]
def Hyp(k,e):return[a*a,a*(c+k*d),c*c+a*b,k*d*d-a*b,b*(c+d)+e*a*b]
modeldata=[('D1_sq_L0',L(k,1,t,0)),('D1_sq_L000',L(k,0,0,0)),('D1_sq_L001',L(k,0,0,1)),('D1_sq_L000_km1',L(-1,0,0,0)),('D1_sq_L001_km1',L(-1,0,0,1)),('D1_sq_L0_t0',L(k,1,0,0)),('D1_sq_L0_t0_km1',L(-1,1,0,0)),('D1_sq_L1_t1',L(k,1,1,1)),('D1_sq_L1_t1_km1',L(-1,1,1,1)),('D1_sq_L0_hyp',Hyp(k,0)),('D1_sq_L1_hyp',Hyp(k,1))]
metadata={'D1_sq_L0': (3, '-4*k**4', 't*(-512 - 512*I)*(k - 1)**3*(t - 1)*(k*t + 1)'), 'D1_sq_L000': (4, '-k**4', '1024*(k - 1)**3*(k + 1)'), 'D1_sq_L001': (4, 'k**4*(k - 1)', '-512*I*(k - 1)**2*(k + 1)'), 'D1_sq_L000_km1': (5, '3', '-1/4096'), 'D1_sq_L001_km1': (5, '9', '-1/4096'), 'D1_sq_L0_t0': (3, '-4*k**4', '(k - 1)**2*(k + 1)/32768'), 'D1_sq_L0_t0_km1': (3, '4', '-1/8192'), 'D1_sq_L1_t1': (4, '4*k**4*(k - 1)', '-3*(k - 1)**3*(k + 1)**2/32768'), 'D1_sq_L1_t1_km1': (5, '9', '-1/2048'), 'D1_sq_L0_hyp': (3, '-4*k**4', 'k**8*(k - 1)**2*(k + 1)**3/16384'), 'D1_sq_L1_hyp': (3, '-4*k**4', '-k**8*(k - 1)**2*(k + 1)**4/32768')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==11
identity_count=0;pf_counts={};hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[k,t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;constraint_minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,l)in zip(N.T*s.Matrix(z),ij):T[j,l]=val;T[l,j]=-val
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
  local={'H'+str(j+1):H[j].as_expr()for j in range(6)};bases=[rr.from_expr(s.sympify(e,locals=local))for e in ident['bases']];targets=[rr.from_expr(s.sympify(m))*v**e for v,e,m in zip(bases,ident['exponents'],ident['multipliers'])];actual=[rr.zero for _ in targets]
  for j,col,e in ident['witness']:assert 0<=j<len(P)and 0<=col<len(targets);actual[col]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',name,len(targets),flush=True)
 indices=[j+1 for j,h in enumerate(H)if h];ident=[i for i in proof['identities']if i['family']==name];assert len(ident)==1 and ident[0]['bases']==['H'+str(j)for j in indices]
assert identity_count==12 and len(hzero)==8 and set(checked)==set(models)
for i in proof['identities']:
 for m in i['multipliers']:
  for f,e in s.factor_list(s.sympify(m),k)[1]:assert f in [k,k-1]
# The entire L0(t=1) line changes plane to the already excluded curvilinear net.
U=L(k,1,1,0);P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(c,-d)))for f in U]);Q=s.Matrix.hstack(*map(tensor_quad,[a*a,a*d,d*d+a*b]));TT=s.Matrix([[1,0,0,0,0],[0,k-1,0,0,0],[0,0,1,1,0]]);assert Q*TT==P and TT[:,[0,1,2]].det()==k-1
for e in [0,1]:
 P=s.Matrix.hstack(*map(tensor_quad,Hyp(k,e)));Q=s.Matrix.hstack(*map(tensor_quad,L(k,1,-1/k,e)));assert(P-Q*s.diag(1,1,1,k,1)).applyfunc(s.cancel)==s.zeros(16,5)
# L1 and the two u=0,w=1 charts are covered by the previously verified real-constraint proposition.
previous=json.loads((ROOT/'certificates/scalar_quarter_real_cyclic_constraints_certificate.json').read_text());assert previous['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square flag ell=c+kd,k!=0,1.','new_full_kernel_charts':11,'membership_identity_count':12,'geometric_boundary':'L0(t=1) restricts to C net;both hyp curves rescaled by nonzero k;all k=-1 intersections included.','dependencies':['scalar_quarter_real_cyclic_constraints','scalar_quarter_one_point_curvilinear_net_complete'],'conclusion':'All graph coefficients and every admissible parameter boundary for k!=0,1 are excluded.','limitations':['The k=1 square flag and square-free flags require separate results.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: every generic-direction square flag of the mixed-axis net is excluded')
