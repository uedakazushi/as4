"""Classify the two-coordinate flag stratum of finite three-point c1 bases."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_two_coordinate_flag_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());constants=proof['constant_cases'];a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('zero0',[a*a,a*(b+c),b*c,b*d,c*d],7,125),('zero1',[a*a,a*(b+c),b*c,b*d,c*d+a*d],7,144),('beta0',[a*a,a*(b+c),b*c+a*d,b*d,c*d],5,21),('beta1',[a*a,a*(b+c),b*c+a*d,b*d,c*d+a*d],5,22),('p0',[a*a,a*(b+c),b*c,b*d,c*d+a*b],7,163),('p1',[a*a,a*(b+c),b*c,b*d,c*d+a*b+a*d],7,165)];cases=[]
for rec,(name,U,n,npf)in zip(constants,expected):
 u=s.symbols('u:'+str(n));assert rec['name']==name and list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);C=s.Matrix(rec['C']);B=Dinv*C*Dinv
 M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1])==55-n
 assert len(rec['selected_coordinates'])==n and [C[j,k]for j,k in rec['selected_coordinates']]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and [list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']] and H==[rr.from_expr(s.sympify(v))for v in rec['H']]
 F=(Z*B).applyfunc(s.expand);cases.append({'u':u,'C':C,'Z':Z,'F':F,'P':P,'H':H,'ring':rr});print('FULL_KERNEL_PASS',name,n,flush=True)
assert all(v==0 for ci in[2,3]for v in cases[ci]['H'])
identity_count=0
for ci in[0,1,4,5]:
 case=cases[ci];rr=case['ring'];u=case['u'];H=case['H'];P=case['P'];rec=constants[ci]
 if ci==0:sets=[([u[6],u[4]+u[5],u[3],u[2],u[0]],[2]),([u[1],u[2],u[3]],[3,4,5])];nil=[0,1]
 elif ci==1:sets=[([u[4],u[3],u[2]-u[5],u[1]],[2,5]),([u[5],u[3],u[2],u[1]],[4])];nil=[0,1,3]
 elif ci==4:sets=[([u[5],u[4]+u[6],u[3],u[1],u[0]+u[2]],[2]),([u[1],u[2],u[3],u[5]],[3])];nil=[0,1,4,5]
 else:sets=[];nil=list(range(6))
 targets=[];ix=0
 for L,hs in sets:
  for k in hs:
   for j,v in enumerate(L):
    kk,jj,e=rec['powers'][ix];assert(kk,jj)==(k+1,j+1)and e in[1,2];targets.append(rr.from_expr(v)*H[k]**e);ix+=1
 assert ix==len(rec['powers']);targets +=[H[j]**2 for j in nil];W=rec['witness'];assert len(W)==len(P)and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((q*rr.from_expr(s.sympify(row[j]))for q,row in zip(P,W)),rr.zero)==target
 identity_count+=len(targets);print('UNIVERSAL_MEMBERSHIPS_PASS',rec['name'],len(targets),flush=True)
assert identity_count==50
pi=s.Matrix([[1,0,0,0],[0,0,0,1]])
for ci in[0,4]:
 case=cases[ci];u=case['u'];sub={u[1]:0,u[2]:0,u[3]:0}
 if ci==4:sub[u[5]]=0
 F=s.kronecker_product(pi,pi)*case['F'].subs(sub,simultaneous=True);assert F[1:,:].applyfunc(s.expand)==s.zeros(3,11)
case=cases[1];u=case['u']
for sub,free in[({u[1]:0,u[2]:u[5],u[3]:0,u[4]:0},[u[0],u[5],u[6]]),({u[1]:0,u[2]:0,u[3]:0,u[5]:0},[u[0],u[4],u[6]])]:
 F=case['F'].subs(sub,simultaneous=True).applyfunc(s.expand);T3=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));assert len(DomainMatrix.from_Matrix(T3).convert_to(s.QQ_I.frac_field(*free)).rref()[1])==42
print('ALL_BAD_BOUNDARY_FAMILIES_EXCLUDED_PASS',flush=True)
# The four-dimensional kernel is complete for every r, by two constant minors.
r=s.symbols('r');rec=proof['generic'];U=list(map(s.sympify,rec['U']));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(4,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,4);assert s.expand(N[:,rec['kernel_pivot']].det())==64
assert len(rec['constraint_rows'])==51;det=DomainMatrix.from_Matrix(M[rec['constraint_rows'],rec['constraint_cols']]).convert_to(s.QQ_I.poly_ring(r)).det().as_expr();assert s.expand(det)==8-8*s.I
uv=s.symbols('u:4');v=s.symbols('v:4');B=s.zeros(11)
for coef,(j,k)in zip(N.T*s.Matrix(uv),ij):B[j,k]=coef;B[k,j]=-coef
D=s.diag(*([1]*5+[-s.I]*6));C0=(D*B*D).applyfunc(s.expand);A=s.Matrix(rec['coordinate_matrix']);assert s.expand(A.det())==-64*s.I;assert [C0[j,k]for j,k in rec['selected_coordinates']]==list(A*s.Matrix(uv));C=C0.subs(dict(zip(uv,A.inv()*s.Matrix(v))),simultaneous=True).applyfunc(s.cancel);assert C==s.Matrix(rec['Cr'])
rr,*_=ring([r,*v],s.QQ);CC=[[rr.from_expr(q)for q in row]for row in C.tolist()]
@lru_cache(None)
def pg(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pg(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pg(ix)];P=[pg(ix).primitive()[1]for ix in indices];assert [list(ix)for ix in indices]==rec['pf_indices']and P==[rr.from_expr(s.sympify(q))for q in rec['pfaffians']];assert rr.from_expr(v[1]**4)in P
rad=[(-1)**j*pg(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [q.as_expr()for q in H]==[v[1]**3-2*v[1]**2*v[3],-v[1]**3-2*v[1]**2*v[3],0,0,0,0]
print('ALL_PARAMETER_GENERIC_FAMILY_EXCLUDED_PASS',flush=True)
p=constants;a,b,c,d=Y;k=s.symbols('k',nonzero=True);h=s.symbols('h');u=s.symbols('u:7')
R=s.zeros(16,6)
rels=[{(1,2):1,(2,1):1},{(0,0):1,(1,2):s.I*k},{(0,1):1,(0,2):1,(1,0):-s.I,(2,0):-s.I},{(3,0):1,(0,3):-1},{(3,1):1,(2,3):s.I,(2,0):-s.I*h},{(3,2):1,(1,3):s.I,(0,2):-h}]
for j,rr in enumerate(rels):
 for (x,y),co in rr.items():R[4*x+y,j]=co
piv=[6,0,1,12,13,14];assert R[piv,:].det()==1
for name,ix,sub,h0 in [('zero0',0,dict.fromkeys(u,0)|{u[1]:1,u[4]:-k,u[5]:k},0),('p0',4,dict.fromkeys(u,0)|{u[0]:-1,u[2]:1,u[4]:k,u[6]:-k},1)]:
 rec=p[ix];Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']]);Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);C=s.Matrix(rec['C']).subs(sub,simultaneous=True);D=s.diag(*([1]*5+[s.I]*6));F=(Z*D*C*D).applyfunc(s.expand);R0=R.subs(h,h0);assert(F-R0*R0[piv,:].inv()*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
 assert all(s.expand(s.sympify(q).subs(sub,simultaneous=True))==0 for q in rec['pfaffians']);print('SOURCE_ALL_K_PASS',name,flush=True)
 CM=C.subs(k,1);rows=list(Zs.T.rref()[1]);kr=[4*x+y for x,y in combinations(range(4),2)]
 def act(G):
  G2=s.kronecker_product(G,G);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[kr,:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);return s.diag(PS,PK)
 B,Dd=s.symbols('B Dd',nonzero=True)
 G=s.diag(B,B,B,Dd)if h0==0 else B*s.eye(4);T=act(G);factor=B**3*Dd if h0==0 else B**4;assert(T*CM*T.T-factor*CM).applyfunc(s.expand)==s.zeros(11)
 G=s.zeros(4);G[0,0]=s.I;G[1,2]=G[2,1]=1;G[3,3]=1 if h0==0 else -s.I
 if h0:G[0,3]=s.I
 T=act(G);CN=(T*CM*T.T).applyfunc(s.expand);loc=next((x,y)for x,y in combinations(range(11),2)if CM[x,y]!=0);fac=s.cancel(CN[loc]/CM[loc]);assert(CN-fac*CM).applyfunc(s.expand)==s.zeros(11);assert G**4==s.eye(4);print('FULL_AUT_GENERATORS_PASS',name,'TOP_FACTOR',fac,flush=True)
# Free-polynomial arithmetic for the Ore derivation identities, without assuming a PBW basis.
def add(*ps):
 out={}
 for p0 in ps:
  for word,co in p0.items():out[word]=s.expand(out.get(word,0)+co)
 return {word:co for word,co in out.items()if co!=0}
def scale(p0,co):return {w:s.expand(c0*co)for w,c0 in p0.items()if s.expand(c0*co)!=0}
def mul(p0,q0):
 out={}
 for w,co in p0.items():
  for v,cc in q0.items():out[w+v]=s.expand(out.get(w+v,0)+co*cc)
 return {w:co for w,co in out.items()if co!=0}
base=rels[:3];sig=[{(0,):1},{(2,):-s.I},{(1,):-s.I}];delta=[{}, {(2,0):s.I*h},{(0,2):h}]
def sigma(p0):return add(*[scale(mul(sig[w[0]],sig[w[1]]),co)for w,co in p0.items()])
def der(p0):return add(*[scale(add(mul(sig[w[0]],delta[w[1]]),mul(delta[w[0]],{(w[1],):1})),co)for w,co in p0.items()])
assert sigma(base[0])==scale(base[0],-1);assert sigma(base[1])==add(base[1],scale(base[0],-s.I*k));assert sigma(base[2])==scale(base[2],-s.I)
aa={(0,):1};cc={(2,):1}
assert add(der(base[0]),scale(add(mul(base[1],aa),scale(mul(aa,base[1]),-1)),-h/(s.I*k)),scale(mul(aa,base[0]),-h))=={}
assert der(base[1])=={}
assert add(der(base[2]),scale(add(mul(base[1],cc),mul(cc,base[1]),scale(mul(base[0],cc),-s.I*k)),-h))=={}
print('ALL_ORE_AUTOMORPHISM_DERIVATION_IDENTITIES_PASS',flush=True)
# Zhang twist in basis(a,x=b+c,y=b-c), and its commutative quadratic-CI dual.
B0=s.zeros(9,3);B0[4,0]=1;B0[8,0]=-1;B0[1,1]=1;B0[3,1]=-s.I;B0[7,2]=1;B0[5,2]=-1;B0[0,2]=-4*s.I/k
rho=s.diag(-s.I,1,-1);Tw=s.kronecker_product(s.eye(3),rho.inv())*B0;assert all(s.Matrix(3,3,Tw[:,j])==s.Matrix(3,3,Tw[:,j]).T for j in range(3))
E=s.zeros(9,3);E[2,0]=E[6,0]=s.Rational(1,2);E[4,1]=1;E[8,1]=-1;E[0,2]=1;E[5,2]=E[7,2]=-2/k;assert Tw.T*E==s.zeros(3);assert E.rank()==3
print('CLIFFORD_TWIST_AND_QUADRATIC_DUAL_PASS',flush=True)

# Relate the three-generator source to the (a,x,y) presentation used in the twist.
Bsource=s.zeros(9,3)
for j,rel in enumerate(base):
 for (x,y),co in rel.items():Bsource[3*x+y,j]=co
G=s.Matrix([[1,0,0],[0,s.Rational(1,2),s.Rational(1,2)],[0,s.Rational(1,2),-s.Rational(1,2)]]);old=s.kronecker_product(G,G)*Bsource;assert DomainMatrix.from_Matrix(B0.row_join(old)).convert_to(s.QQ_I.frac_field(k)).rank()==3
# The commutative dual complete intersection has the expected Artin Hilbert series.
al,xi,nu=s.symbols('al xi nu');gb=s.groebner([al*nu,xi*xi-nu*nu,al*al-4*xi*nu/k],al,xi,nu,domain=s.QQ_I.frac_field(k));lead=[p.LM(order=gb.order).exponents for p in gb.polys]
from itertools import product
hilb=[]
for n in range(5):
 hilb.append(sum(1 for mon in product(range(n+1),repeat=3)if sum(mon)==n and not any(all(a>=b for a,b in zip(mon,lm))for lm in lead)))
assert hilb==[1,3,3,1,0]
# Exact reduction of all six graph coefficients.
a,b,c,d=Y;al,be,ga,de,ep,ze,ub,vc,wd=s.symbols('al be ga de ep ze ub vc wd');U=[a*a,a*(b+c),b*c+al*a*b+be*a*d,b*d+ga*a*b+de*a*d,c*d+ep*a*b+ze*a*d];U2=[a*a,a*(b+c),b*c+(al+vc-ub)*a*b+be*a*d,b*d+(ga+wd)*a*b+(de+ub)*a*d,c*d+(ep-wd)*a*b+(ze+vc)*a*d];subst={b:b+ub*a,c:c+vc*a,d:d+wd*a};ZS=s.Matrix.hstack(*map(tensor_quad,U2));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(subst,simultaneous=True)))for q in U]);rows=list(ZS.subs(dict.fromkeys([al,be,ga,de,ep,ze,ub,vc,wd],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite three-point base with U intersect aV=<a^2,a(b+c)>.','classification':'Exactly two ordinary isomorphism classes Q_h, h=0,1.','relations':['bc+cb=0','a^2+i*bc=0','a*(b+c)=i*(b+c)*a','d*a=a*d','d*b=-i*c*d+h*i*c*a','d*c=-i*b*d+h*a*c'],'regularity':'Three-generator base is a Zhang twist of the quadratic dual of a commutative three-quadric complete intersection. The fourth generator is a genuine Ore extension; all sigma/delta identities checked.','automorphisms':{'h0':'Gm^2 x C4, connected diag(B,B,B,D), generator a->ia,b<->c,d->d','h1':'Gm x C4, connected scalar matrices, generator a->ia,b<->c,d->i(a-d)'},'identity_count':50,'coverage':'One full all-parameter four-dimensional kernel excluded by a fourth-power Pfaffian, six constant kernels, all boundary charts covered, two bad polynomial families have A3>=22.','limitations':['The other four plane-intersection flags and finite supports of size2 or1 remain open, as do c0 and other global strata.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: two-coordinate flag classified by two regular Ore extensions')
