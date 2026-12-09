"""Complete the c1 stratum whose symmetric base contains a reducible planar conic."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_reducible_conic_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;U=[a*a,a*b,a*c,a*d,b*c];Zs=s.Matrix.hstack(*map(tensor_quad,U));Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);ij=list(combinations(range(11),2));u=s.symbols('u:14');C=s.Matrix(proof['C']);Dinv=s.diag(*([1]*5+[s.I]*6));B=Dinv*C*Dinv
M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);rank=len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1]);assert rank==41
selected=proof['selected_coordinates'];assert len(selected)==14 and [C[j,k]for j,k in selected]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
print('FULL_FOURTEEN_DIMENSIONAL_CYCLIC_KERNEL_PASS',flush=True)
rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==142 and [list(ix)for ix in indices]==proof['pf_indices'];pp=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert pp==[rr.from_expr(s.sympify(p))for p in proof['pfaffians']] and HH==[rr.from_expr(s.sympify(p))for p in proof['H']]
def image(poly,sub):return poly.compose({rr.from_expr(k):rr.from_expr(s.sympify(v))for k,v in sub.items()})
# Complete beta=0 branch: the q column is a multiple of the square relation a^2.
zero={u[9]:0,u[12]:0,u[13]:-u[10]};assert C.subs(zero,simultaneous=True)[:,4]==s.Matrix([u[3]]+[0]*10)
# On the other two GO(q)-orbits a shear makes u3=0.
zsrows=list(Zs.T.rref()[1]);edges=list(combinations(range(4),2));krows=[4*j+k for j,k in edges]
def action(G):
 G2=s.kronecker_product(G,G);PS=Zs[zsrows,:].inv()*(G2*Zs)[zsrows,:];PK=(G2*Km)[krows,:];assert (G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);assert(G2*Km-Km*PK).applyfunc(s.expand)==s.zeros(16,6);return s.diag(PS,PK)
vb,vc,vd=s.symbols('vb vc vd');G=s.eye(4);G[0,1]=vb;G[0,2]=vc;G[0,3]=vd;T=action(G);Ct=(T*C*T.T).applyfunc(s.expand);assert s.expand(Ct[0,4]-u[3]-vb*u[9]-vc*u[12]-vd*(u[10]+u[13]))==0;assert [Ct[1,4],Ct[2,4],Ct[3,4]]==[u[9],u[12],u[10]+u[13]]
# The degenerate conic has three nonzero beta orbits.
subs=[{u[3]:0,u[9]:0,u[12]:0,u[13]:1-u[10]},{u[3]:0,u[9]:1,u[12]:1,u[13]:-u[10]},{u[3]:0,u[9]:1,u[12]:0,u[13]:-u[10]}]
for case,sub,record in zip(['transverse','mixed','axis'],subs,proof['normalized_charts']):
 assert record['case']==case and all(s.sympify(record['substitution'][str(k)])==v for k,v in sub.items());P=[image(p,sub)for p in pp];H=[image(h,sub)for h in HH];assert P==[rr.from_expr(s.sympify(p))for p in record['pfaffians']] and H==[rr.from_expr(s.sympify(h))for h in record['H']]
 if case=='transverse':
  L=[2*u[10]-1,u[7],2*u[6]+u[11],2*u[5]+u[8],u[4],u[8]*u[11]+u[2]];targets=[H[0],H[1],H[3],H[2]+rr.from_expr(u[8])*H[5]+rr.from_expr(u[11])*H[4]]+[rr.from_expr(f)*H[k]for k in[4,5]for f in L]
 elif case=='mixed':
  L=[u[10],u[6]**2,(u[8]-u[11])**2,4*u[5]-4*u[6]+u[8]-u[11]];exponents=[[2,1,1,1],[2,1,1,1],[1,1,1,1]];targets=[rr.from_expr(f)*H[k]**e for k,es in zip([0,1,3],exponents)for f,e in zip(L,es)]+[H[k]**2 for k in[2,4,5]]
 else:
  targets=[rr.from_expr(u[10])*H[0]**2,rr.from_expr(u[11]**2)*H[0],rr.from_expr(u[6]**2)*H[0]]+[H[k]**2 for k in[1,2,3,4]]+[H[5]]
 W=record['witness'];assert len(W)==142 and all(len(row)==len(targets)for row in W)
 for k,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[k]))for p,row in zip(P,W)),rr.zero)==target
 print('UNIVERSAL_CHART_IDENTITIES_PASS',case,len(targets),flush=True)
# Coarse necessary conditions suffice: no further splitting of the mixed locus is needed.
axis={u[3]:0,u[9]:1,u[12]:0,u[13]:0,u[10]:0,u[11]:0,u[6]:0};FA=(Z*B.subs(axis,simultaneous=True)).applyfunc(s.expand);pi=s.Matrix([[0,0,1,0],[0,0,0,1]]);assert s.kronecker_product(pi,pi)*FA==s.zeros(4,11);assert 2**7>s.binomial(10,3)
mixed={u[3]:0,u[9]:1,u[12]:1,u[13]:0,u[10]:0,u[6]:0,u[5]:0,u[8]:u[11]};FM=(Z*B.subs(mixed,simultaneous=True)).applyfunc(s.expand);pi=s.Matrix([[0,1,-1,0],[0,0,0,1]]);quot=(s.kronecker_product(pi,pi)*FM).applyfunc(s.expand);assert quot[1:,:]==s.zeros(3,11) and quot[0,1]==1
f0,f1=1,2
for n in range(2,14):f0,f1=f1,f0+f1
assert f1==610>s.binomial(16,3)==560
print('AXIS_AND_MIXED_EXCLUDED_BY_UNIFORM_FREE_QUOTIENTS_PASS',flush=True)
# All nonisotropic candidates reduce by one explicit shear to two coefficients.
branch={u[3]:0,u[9]:0,u[12]:0,u[13]:s.Rational(1,2),u[10]:s.Rational(1,2),u[7]:0,u[6]:-u[11]/2,u[5]:-u[8]/2,u[4]:0,u[2]:-u[8]*u[11]};CB=C.subs(branch,simultaneous=True);canonical=dict.fromkeys(u,0);canonical.update({u[0]:u[0],u[1]:u[1],u[10]:s.Rational(1,2),u[13]:s.Rational(1,2)});Ccan=C.subs(canonical,simultaneous=True);Ts=T.subs({vb:u[11],vc:u[8],vd:0});assert(Ts*CB*Ts.T-Ccan).applyfunc(s.expand)==s.zeros(11)
for p in pp:assert image(p,canonical)==0
Hcan=[s.factor(image(h,canonical).as_expr())for h in HH];assert Hcan[4]==u[0]/2 and Hcan[5]==-u[1]/2
# Two torus orbits: one coefficient nonzero, or both nonzero. Their complete stabilizers follow below.
ga,gb,gc,gd=s.symbols('ga gb gc gd',nonzero=True);GD=s.diag(ga,gb,gc,gd);TD=action(GD);new={u[0]:ga**2*u[0]/(gc*gd),u[1]:ga**2*u[1]/(gb*gd)};assert(TD*Ccan*TD.T/(ga*gb*gc*gd)-Ccan.subs(new,simultaneous=True)).applyfunc(s.cancel)==s.zeros(11)
Gs=s.eye(4);Gs[:,1],Gs[:,2]=s.eye(4)[:,2],s.eye(4)[:,1];Ts=action(Gs);assert(Ts*Ccan*Ts.T-Ccan.subs({u[0]:u[1],u[1]:u[0]},simultaneous=True)).applyfunc(s.expand)==s.zeros(11)
# A_tau is a graded iterated Ore extension; the four overlaps give an independent polynomial check.
tau=s.symbols('tau');model=canonical|{u[0]:1,u[1]:tau};F=(Z*B.subs(model,simultaneous=True)).applyfunc(s.expand)
# Ordered letters are a,b,d,c. Every right-hand side is smaller in degree lexicographic order.
rules={(1,0):{(0,1):s.I},(2,0):{(0,2):-s.I},(2,1):{(1,2):1,(0,0):2*s.I*tau},(3,0):{(0,3):s.I},(3,1):{(1,3):-1},(3,2):{(2,3):1,(0,0):-2*s.I}}
@lru_cache(None)
def nf(word):
 for j in range(len(word)-1):
  if word[j:j+2]in rules:
   out={}
   for w,coef in rules[word[j:j+2]].items():
    for v,c0 in nf(word[:j]+w+word[j+2:]).items():out[v]=s.expand(out.get(v,0)+coef*c0)
   return {v:c0 for v,c0 in out.items()if c0!=0}
 return {word:s.S.One}
for i,j,k in combinations(range(4),3):
 word=(k,j,i);out={}
 for side,sign in [(0,1),(1,-1)]:
  for w,coef in rules[word[side:side+2]].items():
   for v,c0 in nf(word[:side]+w+word[side+2:]).items():out[v]=s.expand(out.get(v,0)+sign*coef*c0)
 assert all(v==0 for v in out.values())
order=[0,1,3,2];R=s.zeros(16,6);piv=[]
for col,(lhs,rhs)in enumerate(rules.items()):
 i,j=(order[v]for v in lhs);piv.append(4*i+j);R[4*i+j,col]=1
 for word,coef in rhs.items():i,j=(order[v]for v in word);R[4*i+j,col]-=coef
assert R[piv,:]==s.eye(6) and(F-R*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
unit_minor=s.expand(image(pf((0,1,2,3,4,9)),canonical).as_expr().subs({u[0]:1,u[1]:tau}));assert unit_minor!=0 and not unit_minor.free_symbols
print('ALL_PARAMETER_PBW_AND_EXACT_ORIGINAL_RELATION_SPACES_PASS',flush=True)
# Complete stabilizers, after the necessity argument in the proof.
G0=s.diag(ga,gb,ga**2/gd,gd);T0=action(G0);Czero=Ccan.subs({u[0]:1,u[1]:0});assert(T0*Czero*T0.T-ga**3*gb*Czero).applyfunc(s.cancel)==s.zeros(11)
Cone=Ccan.subs({u[0]:1,u[1]:1});G1=s.diag(ga,ga**2/gd,ga**2/gd,gd);T1=action(G1);assert(T1*Cone*T1.T-ga**5/gd*Cone).applyfunc(s.cancel)==s.zeros(11);assert G1*Gs==Gs*G1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All coefficients of scalar Nakayama +/-i c1 whose symmetric base contains a reduced reducible planar conic.','projection':['a^2','a*b','a*c','a*d','b*c'],'full_cyclic_kernel_dimension':14,'selected_coordinates':selected,'normalized_chart_identity_counts':[16,15,8],'axis_quotient':'free<c,d>, degree7 dimension128 >120','mixed_quotient':'free<v,w>/(v^2), degree13 dimension610 >560','transverse_shear':{'b':'b+u11*a','c':'c+u8*a'},'canonical_family_relations':['a*b=-i*b*a','a*c=-i*c*a','a*d=i*d*a','b*c+c*b=0','c*d-d*c=-2*i*a^2','b*d-d*b=-2*i*tau*a^2'],'regular_parameters':'All tau; exactly tau=0 and tau=1 represent the two ordinary isomorphism classes.','automorphisms':{'tau0':'Gm^3: diag(A,B,A^2/D,D)','tau1':'Gm^2 x C2: diag(A,A^2/D,A^2/D,D) and swap(b,c).'},'limitations':['Line-supported projections, finite base schemes without four independent points, c0 and other global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete reducible-conic c1 classification into two regular classes')
