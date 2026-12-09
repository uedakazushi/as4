"""Complete c1 line projections whose binary-quadratic intersection is degenerate."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_degenerate_pencil_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('rank2_zero',[a*a,a*b,a*c-b*d,a*d,b*c],10,112),('rank2_one',[a*a,a*b,a*c-b*d,a*d+b*b,b*c],7,0),('fixed_zero',[a*a,a*b,a*c,a*d,b*d],14,142),('fixed_c',[a*a,a*b,a*c+b*b,a*d,b*d],12,129),('fixed_d',[a*a,a*b,a*c,a*d+b*b,b*d],10,102),('open_zero',[a*a,a*b,a*d,b*c,b*d],12,133),('open_one',[a*a,a*b,a*d+b*b,b*c,b*d],9,113)];cases=[]
for rec,(name,U,n,npf)in zip(proof['cases'],expected):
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
# Every polynomial membership is checked directly, without invoking a Groebner engine.
identity_count=0
for rec in proof['charts']:
 ci=rec['case_index'];case=cases[ci];rr=case['ring'];u=case['u'];sub={s.Symbol(k):s.sympify(v)for k,v in rec['substitution'].items()};mapping={rr.from_expr(k):rr.from_expr(v)for k,v in sub.items()};P=[p.compose(mapping)for p in case['P']];H=[h.compose(mapping)for h in case['H']];name=rec['name']
 assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']] and H==[rr.from_expr(s.sympify(v))for v in rec['H']]
 if name in['rank2_zero','fixed_d','open_one']:
  var=u[7]if name=='open_one'else u[9];es=[2,1,1,1,1,1]if name=='open_one'else[2,1,2,1,1,1];targets=[rr.from_expr(var)*h**e for h,e in zip(H,es)]
 elif name in['fixed_c_one','open_zero_u9one']:targets=H
 elif name=='open_zero_u8one':targets=[rr.from_expr(v)for v in[u[1],u[11],2*u[4]*u[9]-u[2]*u[10]+u[3]-2*u[4]]]
 else:
  assert name=='open_zero_y0';targets=[rr.from_expr(u[6]),rr.from_expr(u[7]),rr.from_expr(u[3]-2*u[4]),rr.from_expr(u[2])*H[2]]+[H[j]for j in[0,1,3,4,5]]
 targets=[v for v in targets if v];assert targets==[rr.from_expr(s.sympify(v))for v in rec['targets']];W=rec['witness'];assert len(W)==len(P) and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(P,W)),rr.zero)==target
 identity_count+=len(targets);print('CHART_MEMBERSHIP_PASS',name,len(targets),flush=True)
assert identity_count==41
# Direct exclusions, with all original eleven columns.
for ci,var in[(0,9),(4,9),(3,10)]:
 case=cases[ci];u=case['u'];F=case['F'].subs(u[var],0);assert F[:,10]==s.I*u[6]*tensor_quad(a*a);assert s.kronecker_product(pi,pi)*F.subs(u[6],0)==s.zeros(4,11)
assert s.kronecker_product(pi,pi)*cases[1]['F']==s.zeros(4,11)
assert s.kronecker_product(pi,pi)*cases[6]['F'].subs(cases[6]['u'][7],0)==s.zeros(4,11)
case=cases[5];u=case['u'];C=case['C'];Z=case['Z'];F=case['F'];rr=case['ring'];assert s.kronecker_product(pi,pi)*F.subs({u[8]:0,u[9]:0})==s.zeros(4,11)
assert 2**7>s.binomial(10,3)
# The fixed-zero projection is exactly the previous reducible conic with c,d swapped.
Gswap=s.eye(4);Gswap[:,2],Gswap[:,3]=s.eye(4)[:,3],s.eye(4)[:,2];Zred=s.Matrix.hstack(*map(tensor_quad,[a*a,a*b,a*c,a*d,b*c]));assert s.kronecker_product(Gswap,Gswap)*Zred==cases[2]['Z'][:,:5][:,[0,1,3,2,4]]
# Full stabilizer of the line-plus-point projection and its two unipotent normalizations.
Zs=Z[:,:5];Km=Z[:,5:];rows=list(Zs.T.rref()[1]);kr=[4*j+k for j,k in combinations(range(4),2)]
def action(G):
 G2=s.kronecker_product(G,G);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[kr,:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);assert(G2*Km-Km*PK).applyfunc(s.expand)==s.zeros(16,6);return s.diag(PS,PK)
x,z,e=s.symbols('x z e');Gs=s.eye(4);Gs[0,2]=x;Gs[0,3]=z;Gs[3,2]=e;Ts=action(Gs);Cn=C.subs({u[1]:0,u[11]:0,u[8]:1});Ct=(Ts*Cn*Ts.T).applyfunc(s.expand)
selected=proof['cases'][5]['selected_coordinates'];changed=[Ct[j,k]for j,k in selected]
expected_changed=[u[0]+u[10]*z*z+u[2]*x+u[3]*z-u[5]*z+u[9]*x*z,0,u[2]+u[9]*z,e*u[2]+e*u[9]*z+u[10]*z+u[3],(e*u[2]+e*u[9]*z+u[10]*z+2*u[4])/2,-u[10]*z+u[5]-u[9]*x,u[6],e*u[6]+u[7],1,u[9],e*u[9]+u[10],0];assert all(s.expand(v-w)==0 for v,w in zip(changed,expected_changed))
norm={z:-u[2]/u[9],e:-u[10]/u[9],x:u[5]/u[9]+u[10]*u[2]/u[9]**2};assert all(s.cancel(changed[j].subs(norm,simultaneous=True))==0 for j in[2,5,10])
# In the nonzero-y chart, direct specialized Pfaffians force two exceptional roots.
y=s.symbols('y');normal={u[1]:0,u[2]:0,u[5]:0,u[8]:1,u[9]:y,u[10]:0,u[11]:0,u[3]:2*(1-y)*u[4]};pn=[s.expand(p.as_expr().subs(normal,simultaneous=True))for p in case['P']];hn=[s.factor(h.as_expr().subs(normal,simultaneous=True))for h in case['H']]
assert all(s.expand(v)in pn for v in[-u[0]*y**2,2*u[4]*y*(y*y-2*y+2),-2*u[4]*u[6]*y*y])
assert all(s.expand(h.subs({u[0]:0,u[4]:0}))==0 for h in hn)
for root in[1+s.I,1-s.I]:
 sub=dict.fromkeys(u,0)|{u[3]:2*(1-root)*u[4],u[4]:u[4],u[7]:u[7],u[8]:1,u[9]:root};FR=F.subs(sub,simultaneous=True).applyfunc(s.expand);T3=s.kronecker_product(s.eye(4),FR).row_join(s.kronecker_product(FR,s.eye(4)));assert len(DomainMatrix.from_Matrix(T3).convert_to(s.QQ_I.frac_field(u[4],u[7])).rref()[1])==42
print('BOTH_EXCEPTIONAL_ROOT_FAMILIES_HAVE_A3_AT_LEAST22_PASS',flush=True)
# y=0 yields the full four-parameter Ore family, with c1 exactly when Delta is nonzero.
t,p,q,r=s.symbols('t p q r');model=dict.fromkeys(u,0)|{u[0]:t,u[3]:2*p,u[4]:p,u[5]:q,u[8]:1,u[10]:r};CM=C.subs(model,simultaneous=True);FM=F.subs(model,simultaneous=True).applyfunc(s.expand);Delta=2*p*q+r*t
assert all(s.expand(h.as_expr().subs(model,simultaneous=True)-v)==0 for h,v in zip(case['H'],[0,0,2*Delta,0,0,0]));assert all(s.expand(v.as_expr().subs(model,simultaneous=True))==0 for v in case['P'])
@lru_cache(None)
def pfmodel(ix):
 if not ix:return s.S.One
 return s.expand(sum((-1)**j*CM[ix[0],ix[j]]*pfmodel(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
assert pfmodel((1,3,4,6,7,10))in[1,-1]
rules={(1,0):{(0,1):s.I},(2,0):{(0,2):1},(2,1):{(1,2):-s.I},(3,0):{(0,3):1,(0,0):2*s.I*p,(0,2):s.I*r},(3,1):{(1,3):-s.I,(0,1):-s.I*(4*p+q),(1,2):-r},(3,2):{(2,3):1,(0,0):-s.I*t,(0,2):s.I*q}}
@lru_cache(None)
def nf(w):
 for j in range(len(w)-1):
  if w[j:j+2]in rules:
   out={}
   for v,c0 in rules[w[j:j+2]].items():
    for v2,c1 in nf(w[:j]+v+w[j+2:]).items():out[v2]=s.expand(out.get(v2,0)+c0*c1)
   return {v:c0 for v,c0 in out.items()if c0!=0}
 return {w:s.S.One}
for i,j,k in combinations(range(4),3):
 word=(k,j,i);out={}
 for side,sign in[(0,1),(1,-1)]:
  for w,c0 in rules[word[side:side+2]].items():
   for v,c1 in nf(word[:side]+w+word[side+2:]).items():out[v]=s.expand(out.get(v,0)+sign*c0*c1)
 assert all(v==0 for v in out.values())
order=[0,1,3,2];R=s.zeros(16,6);piv=[]
for col,(lhs,rhs)in enumerate(rules.items()):
 aa,bb=(order[v]for v in lhs);piv.append(4*aa+bb);R[4*aa+bb,col]=1
 for w,co in rhs.items():aa,bb=(order[v]for v in w);R[4*aa+bb,col]-=co
assert R[piv,:]==s.eye(6)and(FM-R*FM[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
print('ALL_PARAMETER_ORE_PBW_AND_FULL_RELATION_SPACES_PASS',flush=True)
# Full normalizer action; this also proves the stated sufficiency of every isomorphism.
A,Bb,Cc,Dd=s.symbols('A Bb Cc Dd',nonzero=True);X,E,Z0=s.symbols('X E Z0');G=s.Matrix([[A,0,X,Z0],[0,Bb,0,0],[0,0,Cc,0],[0,0,E,Dd]]);T=action(G);new={p:(A*p+r*Z0/2)/Cc,q:(A*q-r*Z0)/Cc,r:Dd*r/Cc,t:(A*A*t+A*(2*p-q)*Z0+r*Z0**2)/(Cc*Dd)};assert(T*CM*T.T/(A*Bb*Cc*Dd)-CM.subs(new,simultaneous=True)).applyfunc(s.cancel)==s.zeros(11)
assert s.cancel(Delta.subs(new,simultaneous=True)-A*A/Cc**2*Delta)==0;assert s.cancel((2*p+q).subs(new,simultaneous=True)-A/Cc*(2*p+q))==0
# r!=0: shear p to zero, then Delta to one; lambda^2 is the complete invariant.
ss={p:p+r*z/2,q:q-r*z,r:r,t:t+(2*p-q)*z+r*z*z};assert s.cancel(ss[p].subs(z,-2*p/r))==0 and s.cancel(ss[t].subs(z,-2*p/r)-Delta/r)==0
lam,rho=s.symbols('lam rho');Irep={t:1,p:0,q:lam,r:1};Drep={t:0,p:s.Rational(1,2),q:rho,r:0};Jrep={t:1,p:s.Rational(1,2),q:1,r:0};flip={A:-1,Bb:1,Cc:1,Dd:1,X:0,E:0,Z0:0};assert CM.subs(Irep).subs(lam,-lam)==(T*CM*T.T/(A*Bb*Cc*Dd)).subs(Irep).subs(flip)
# Concrete automorphisms for all parameter strata, including both enhanced stabilizers.
for rep,gs in[(Irep,{Cc:A,Dd:A,Z0:0}),(Irep|{q:0},{Cc:-A,Dd:-A,Z0:0}),(Drep,{Cc:A,Z0:0}),(Drep|{q:1},{Cc:A}),(Jrep,{Cc:A,Dd:A})]:
 lhs=(T*CM*T.T/(A*Bb*Cc*Dd)-CM).subs(rep).subs(gs,simultaneous=True).applyfunc(s.cancel);assert lhs==s.zeros(11)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All c1 scalar Nakayama +/-i projections U contained in L*V with U intersect Sym^2(L) equivalent to span(a^2,ab).','projection_orbits':7,'cyclic_kernel_dimensions':[v[2]for v in expected],'membership_identity_count':41,'exceptional_nonzero_y_roots':'1+i and1-i: full polynomial families have A3>=22','positive_projections':['reduced conic, already classified into two classes','line plus point: the four-parameter Ore family below'],'Ore_parameters':'(t,p,q,r) with Delta=2*p*q+r*t !=0 for c1; all parameters define regular Ore algebras.','Ore_relations':['b*a=i*a*b','d*a=a*d','d*b=-i*b*d','c*a=a*c+2*i*p*a^2+i*r*a*d','c*d=d*c-i*t*a^2+i*q*a*d','c*b=-i*b*c-i*(4*p+q)*a*b-r*b*d'],'ordinary_representatives':{'I_lambda':'(t,p,q,r)=(1,0,lambda,1); lambda modulo sign, invariant theta=lambda^2 in k','D_rho':'(0,1/2,rho,0); rho in k*, with rho exactly invariant','J':'(1,1/2,1,0)'},'automorphisms':{'common_matrix':'[[A,0,X,Z],[0,B,0,0],[0,0,C,0],[0,0,E,D]], A*B*C*D !=0','I_lambda_nonzero':'A=C=D, Z=0; Gm^2 x Ga^2','I_0':'A=+/-C, D=C, Z=0; (Gm^2 x Ga^2) semidirect C2, negating the a-addition','D_rho_not1':'A=C, Z=0; B,D arbitrary, X,E arbitrary','D_1':'A=C; B,D arbitrary, X,E,Z arbitrary','J':'A=C=D; B arbitrary, X,E,Z arbitrary; Gm^2 x upper-unitriangular3'},'limitations':['Intersection dimension1, finite base without four independent points, c0 and other global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: complete degenerate-binary-pencil c1 classification')
