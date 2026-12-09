"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_plane_pencil_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





models={
 'C_outside10':([a*b,a*c,a*d,c*c+a*a,d*d],7,1,(1+s.I)/2),
 'C_outside11':([a*b,a*c,a*d,c*c+a*a,d*d+a*a],7,1,(-1+s.I)/2),
 'T_outside10':([a*b,a*c,a*d,c*c+a*a,b*c+d*d],7,4,s.I/8),
 'T_outside01':([a*b,a*c,a*d,c*c,b*c+d*d+a*a],7,1,-s.Rational(1,4)),
 'C_cd00':([a*a,a*c,a*d,c*c,d*d],10,1,-2+2*s.I),
 'C_cd10':([a*a,a*c,a*d,c*c+a*b,d*d],10,12,s.Rational(3,2)),
 'C_cd11':([a*a,a*c,a*d,c*c+a*b,d*d+a*b],10,36,-9*s.I/4),
 'C_bc0':([a*a,a*b,a*c,c*c,d*d],7,1,8+8*s.I),
 'C_bc1':([a*a,a*b,a*c,c*c+a*d,d*d],7,12,-12+12*s.I),
 'C_bcd':([a*a,a*b,a*(c+d),c*c,d*d],7,1,-8-8*s.I),
 'T_cd0':([a*a,a*c,a*d,c*c,b*c+d*d],10,2,(1+s.I)/8),
 'T_cd1':([a*a,a*c,a*d,c*c+a*b,b*c+d*d],10,16,s.Rational(1,8)),
 'T_bc0':([a*a,a*b,a*c,c*c,b*c+d*d],7,1,4),
 'T_bc1':([a*a,a*b,a*c,c*c+a*d,b*c+d*d],7,12,6*s.I),
 'T_bd':([a*a,a*b,a*d,c*c,b*c+d*d],7,2,1)
};assert len(proof['families'])==15;identity_count=0;pf_counts={};hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name.removeprefix('one_pencil_');U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if tail=='C_cd00':
  assert all(s.diff(q,b)==0 for q in U);print('PROPER_VARIABLE_SUPPORT_EXCLUDED',name,flush=True);continue
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  extra=[rr.from_expr(s.sympify(v))for v in ident['extra']];generators=P+extra;gs=[rr.from_expr(s.sympify(v))for v in ident['g']]or[rr.one];bases=[g*h for g in gs for h in H];assert len(bases)==len(ident['exponents']);targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]+=generators[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',ident['name'],len(targets),flush=True)
 if tail=='C_cd10':
  sub={vv[6]:0,vv[8]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert FF[:,5]==vv[2]*tensor_quad(a*a)/2
  # The additional six identities in I+(xi6,xi8,xi2) force xi2!=0 when H!=0.
 elif tail=='C_cd11':
  sub={vv[5]:0,vv[6]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert FF[:,5]==(vv[2]+vv[4])*tensor_quad(a*a)/2
  assert all(s.expand(h.subs(sub,simultaneous=True).subs(vv[4],-vv[2]))==0 for h in hs)
 elif tail=='T_cd0':
  sub={vv[7]:0,vv[8]:0,vv[9]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert FF[:,4]==2*vv[5]*tensor_quad(a*a)
  assert all(s.expand(h.subs(sub,simultaneous=True).subs(vv[5],0))==0 for h in hs)
 else:assert tail=='T_cd1'
assert identity_count==54 and len(hzero)==10 and set(checked)==set(models)
# Plane-pencil transformations and the complete plane-flag cover.
B,C,D,X,Z,rr0,ss0,tt0,al,ga,de=s.symbols('B C D X Z rr0 ss0 tt0 al ga de',nonzero=True)
normal=s.Matrix([rr0,ss0,tt0]);LC=s.Matrix([[B,0,0],[X,C,0],[Z,0,D]]);dual=LC.T.inv()*normal
assert(dual-s.Matrix([rr0/B-X*ss0/(B*C)-Z*tt0/(B*D),ss0/C,tt0/D])).applyfunc(s.cancel)==s.zeros(3,1)
# C: s=t=0; one nonzero coordinate; two nonzero coordinates, with c,d exchange allowed.
assert(dual.subs({B:1,C:1,D:1,X:rr0/ss0,Z:0},simultaneous=True)-s.Matrix([0,ss0,tt0])).applyfunc(s.cancel)==s.zeros(3,1)
assert(dual.subs({B:1,C:1,D:1,ss0:0,X:0,Z:rr0/tt0},simultaneous=True)-s.Matrix([0,0,tt0])).applyfunc(s.cancel)==s.zeros(3,1)
LT=s.Matrix([[D*D/C,0,0],[Z,C,X],[-2*D*X/C,0,D]]);assert s.cancel(LT.det()-D**3)==0
sub={b:D*D*b/C-2*D*X*d/C+Z*c,c:C*c,d:D*d+X*c}
assert s.expand((c*c).subs(sub,simultaneous=True)-C*C*c*c)==0
assert s.expand((b*c+d*d).subs(sub,simultaneous=True)-D*D*(b*c+d*d)-(C*Z+X*X)*c*c)==0
dualT=(LT.T.inv()*normal).applyfunc(s.cancel)
assert(dualT.subs({C:1,D:1,X:tt0/ss0,Z:rr0/ss0},simultaneous=True)-s.Matrix([0,ss0,0])).applyfunc(s.cancel)==s.zeros(3,1)
assert(dualT.subs({C:1,D:1,ss0:0,X:-rr0/(2*tt0),Z:0},simultaneous=True)-s.Matrix([0,0,tt0])).applyfunc(s.cancel)==s.zeros(3,1)
assert dualT.subs({ss0:0,tt0:0})==s.Matrix([C*rr0/D**2,0,0])
def Ccd(u,v):return[a*a,a*c,a*d,c*c+u*a*b,d*d+v*a*b]
def Cbc(u,v):return[a*a,a*b,a*c,c*c+u*a*d,d*d+v*a*d]
def Cbcd(u,v):return[a*a,a*b,a*(c+d),c*c+u*a*d,d*d+v*a*d]
def Tcd(u,v):return[a*a,a*c,a*d,c*c+u*a*b,b*c+d*d+v*a*b]
def Tbc(u,v):return[a*a,a*b,a*c,c*c+u*a*d,b*c+d*d+v*a*d]
def Tbd(u,v):return[a*a,a*b,a*d,c*c+u*a*c,b*c+d*d+v*a*c]
def space(source,target,change):
 A=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(change,simultaneous=True)))for q in source]);B=s.Matrix.hstack(*map(tensor_quad,target));rows=list(B.subs({u:0,v:0,t:0,x:0,y:0}).T.rref()[1]);dd=s.factor(B[rows,:].det());assert dd!=0 and not dd.free_symbols;T=(B[rows,:].inv()*A[rows,:]).applyfunc(s.cancel);assert(B*T-A).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return T
assert space(Cbc(u,v),Cbc(u,0),{d:d-v*a/2}).det()==1
assert space(Cbcd(u,v),Cbcd(0,0),{c:c+u*a/2,d:d-v*a/2}).det()==1
assert space(Tcd(u,v),Tcd(u,0),{c:c-v*a}).det()==1
assert space(Tbc(u,v),Tbc(u,0),{d:d-v*a/2}).det()==1
assert space(Tbd(u,v),Tbd(0,0),{c:c-u*a/2,b:b-v*a}).det()==1
for f in [Cbc,Tcd,Tbc]:
 T=space(f(u,0),f(1,0),{a:a/u});assert s.cancel(T.det())!=0
space(Ccd(ga*ga,de*de),Ccd(1,1),{c:ga*c,d:de*d});space(Ccd(ga*ga,0),Ccd(1,0),{c:ga*c});space(Ccd(0,u),Ccd(u,0),{c:d,d:c})
def outside(typ,t,v):return[a*b,a*c,a*d,c*c+t*a*a,(d*d if typ=='C'else b*c+d*d)+v*a*a]
assert space(outside('T',t,v),outside('T',t,v-Z*t),{b:b+Z*c}).det()==1
space(outside('C',ga*ga,de*de),outside('C',1,1),{c:ga*c,d:de*d});space(outside('C',ga*ga,0),outside('C',1,0),{c:ga*c});space(outside('C',0,t),outside('C',t,0),{c:d,d:c})
space(outside('T',ga*ga,0),outside('T',1,0),{c:ga*c,b:b/ga});space(outside('T',0,de*de),outside('T',0,1),{d:de*d,b:de*de*b})
for typ in ['C','T']:assert [q.subs({a:1,b:0,c:0,d:0},simultaneous=True)for q in outside(typ,0,0)]==[0]*5
# The two plane pencils have precisely the b-point, each of length four.
for qs,expected in [([c*c,d*d],[c*c,d*d]),([c*c,b*c+d*d],[c+d*d,d**4])]:
 gb=s.groebner([q.subs(b,1)for q in qs],c,d);assert[p.as_expr()for p in gb.polys]==expected
for qs in [[c*c,d*d],[c*c,b*c+d*d]]:assert not any(q.has(b)for q in [s.expand(v.subs(b,0))for v in qs])
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly one support point,and a support plane with restriction dimension two.','conclusion':'All such objects are excluded;intersection dimension three is impossible.','full_kernel_count':15,'polynomial_identity_count':54,'exclusions':'Ten H-zero kernels;one proper-variable-support model;one all-H-nilpotent model;three forced actual-square models.','coverage':'Two plane-pencil normal forms;all three square-containing plane flags for each;all full graph coefficients;all normalized zero/nonzero cases.','limitations':['The plane-pencil local classification uses the written complete-intersection argument.','Other one-support plane restriction dimensions remain incomplete.','Independent audit, novelty search and global classification remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: finite one-support plane pencils excluded')
