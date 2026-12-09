"""Complete c1 line projections whose binary-quadratic intersection has rank two."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_ranktwo_binary_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('nd_zero',[a*b,a*c,a*d,b*c,b*d],12,157),('nd_one',[a*b,a*c+b*b,a*d,b*c,b*d],9,141),('nd_both',[a*b,a*c+b*b,a*d,b*c+a*a,b*d],7,56),('nd_full',[a*b,a*c+b*b,a*d,b*c,b*d+a*a],6,105)];cases=[]
for rec,(name,U,n,npf)in zip(proof,expected):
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
# The rank-one matrix with both nonzero rows has symmetric rank at most four identically.
assert all(h==0 for h in cases[2]['H'])
# The zero graph is the already classified edge projection, under a pair swap.
Gedge=s.zeros(4)
for j in range(4):Gedge[j^2,j]=1
Ze=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]));assert s.kronecker_product(Gedge,Gedge)*Ze==cases[0]['Z'][:,:5][:,[1,3,2,4,0]]
identity_count=0
for ci in[1,3]:
 case=cases[ci];u=case['u'];rr=case['ring'];H=case['H'];P=case['P'];rec=proof[ci]
 if ci==1:
  L=[u[8],u[4],2*u[3]-u[6],u[0],u[2]*(u[5]+u[6])-u[1]*u[7],u[2]*u[6]**2+2*u[1]*u[5]*u[7],u[1]*(2*u[5]**2+2*u[5]*u[6]+u[6]**2)];exponents=[[2,1,1,2,1,1,1],[2,2,2,2,2,2,1],[1,1,1,2,1,1,1]];targets=[rr.from_expr(v)*H[k]**e for k,es in zip([3,4,5],exponents)for v,e in zip(L,es)]+[H[k]**e for k,e in zip([0,1,2],[3,2,3])]
 else:
  L=[u[4]+u[5],u[0],u[1],u[2],u[3]];targets=[rr.from_expr(v)*H[k]**e for k,es in zip([0,5],[[1,1,2,2,1],[1,1,1,1,1]])for v,e in zip(L,es)]+[H[2]**2,H[3]**2];assert H[1]==H[4]==0
 W=rec['witness'];assert len(W)==len(P)and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(P,W)),rr.zero)==target
 identity_count+=len(targets);print('UNIVERSAL_MEMBERSHIPS_PASS',rec['name'],len(targets),flush=True)
assert identity_count==36
# Both quadratic-root branches are excluded uniformly, including their u1=0 boundary.
case=cases[1];u=case['u']
for lam0 in[(-1+s.I)/2,(-1-s.I)/2]:
 sub=dict.fromkeys(u,0)|{u[1]:u[1],u[2]:-2*lam0*u[1]*u[7],u[3]:s.Rational(1,2),u[5]:lam0,u[6]:1,u[7]:u[7]};F=case['F'].subs(sub,simultaneous=True).applyfunc(s.expand);T3=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));assert len(DomainMatrix.from_Matrix(T3).convert_to(s.QQ_I.frac_field(u[1],u[7])).rref()[1])==43
print('BOTH_QUADRATIC_ROOT_BRANCHES_A3_AT_LEAST21_PASS',flush=True)
lam,h=s.symbols('lam h');M=lam*(1+s.I)+1;N=lam*(1+s.I)+s.I;k=M/N
for name,ix,sub,rules in [('nd_one',1,{3:s.Rational(1,2),5:lam,6:1,7:h},{(1,0):{(0,1):k},(2,0):{(0,2):-1},(2,1):{(1,2):s.I},(3,0):{(0,3):-s.I/k,(1,1):-2*s.I*lam/M,(0,2):2*h/M},(3,1):{(1,3):k,(1,2):2*h/N},(3,2):{(2,3):1}}),('nd_full',3,{4:-1,5:1},{(1,0):{(0,1):-1},(2,0):{(0,2):-1},(2,1):{(1,2):s.I,(0,0):s.I-1},(3,0):{(0,3):s.I,(1,1):s.I-1},(3,1):{(1,3):-1},(3,2):{(2,3):1,(0,1):2}})]:
 rec=proof[ix];u=s.symbols('u:'+str(rec['kernel_dimension']));sd=dict.fromkeys(u,0)|{u[j]:v for j,v in sub.items()};C=s.Matrix(rec['C']);CM=C.subs(sd,simultaneous=True);Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in rec['U']]);Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);D=s.diag(*([1]*5+[s.I]*6));F=Z*D*CM*D
 assert all(s.expand(s.sympify(p).subs(sd,simultaneous=True))==0 for p in rec['pfaffians'])
 hh=[s.expand(s.sympify(v).subs(sd,simultaneous=True))for v in rec['H']]
 assert hh==([0,0,0,0,0,lam/2]if name=='nd_one'else[2,0,0,0,0,-2])
 @lru_cache(None)
 def nf(w):
  for j in range(len(w)-1):
   if w[j:j+2]in rules:
    out={}
    for v,c0 in rules[w[j:j+2]].items():
     for v2,c1 in nf(w[:j]+v+w[j+2:]).items():out[v2]=s.cancel(out.get(v2,0)+c0*c1)
    return {v:c0 for v,c0 in out.items()if c0!=0}
  return {w:s.S.One}
 for i,j,l in combinations(range(4),3):
  word=(l,j,i);out={}
  for side,sign in[(0,1),(1,-1)]:
   for w,c0 in rules[word[side:side+2]].items():
    for v,c1 in nf(word[:side]+w+word[side+2:]).items():out[v]=s.cancel(out.get(v,0)+sign*c0*c1)
  assert all(v==0 for v in out.values()),(name,out)
 order=[0,1,3,2];R=s.zeros(16,6);piv=[]
 for col,(lhs,rhs)in enumerate(rules.items()):
  a,b=(order[v]for v in lhs);piv.append(4*a+b);R[4*a+b,col]=1
  for w,co in rhs.items():a,b=(order[v]for v in w);R[4*a+b,col]-=co
 assert R[piv,:]==s.eye(6)and(F-R*F[piv,:]).applyfunc(s.cancel)==s.zeros(16,11)
 rows=list(Zs.T.rref()[1]);kr=[4*a+b for a,b in combinations(range(4),2)]
 def action(G):
  G2=s.kronecker_product(G,G);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[kr,:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);return s.diag(PS,PK)
 A,B,Dd=s.symbols('A B Dd',nonzero=True);E=s.symbols('E');Cc=B**2/A
 if name=='nd_one':
  G=s.diag(A,B,Cc,Dd);G[3,2]=E;T=action(G);hn=(Dd*h+E*(lam+1))/Cc;diff=(T*CM*T.T/(A*B*Cc*Dd)-CM.subs(h,hn)).applyfunc(s.cancel);assert diff==s.zeros(11)
 else:
  G=s.diag(A,B,Cc,A*A/B);T=action(G);assert(T*CM*T.T/(A*A*B*B)-CM).applyfunc(s.cancel)==s.zeros(11);G=s.zeros(4)
  for j in range(4):G[j^1,j]=1
  T=action(G);assert(T*CM*T.T+CM)==s.zeros(11)
 print(name,'ALL_ORE_RELATIONS_OVERLAPS_AND_ACTIONS_PASS',flush=True)

# The complete ordinary isomorphism classification follows from the full normalizers.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All scalar Nakayama +/-i c1 line projections with U intersect Sym^2(L) spanned by a rank-two binary quadratic.','projection_orbits':['zero graph: edge, already classified','one nonzero graph row: the family below','proportional nonzero graph rows: all H identically zero, excluded','invertible graph: one regular class'],'identity_count':36,'excluded_roots':'lambda=(-1+i)/2,(-1-i)/2: full two-parameter polynomial families have A3>=21','regular_family':'lambda in k excluding0 and(-1+/-i)/2, all h; M=lambda(1+i)+1,N=lambda(1+i)+i,k=M/N','family_relations':['b*a=k*a*b','d*a=-a*d','d*b=i*b*d','c*a=-(i/k)*a*c-(2*i*lambda/M)*b^2+(2*h/M)*a*d','c*b=k*b*c+(2*h/N)*b*d','c*d=d*c'],'ordinary_isomorphisms':'lambda is exact; for lambda!=-1 all h reduce to0; for lambda=-1 there are h=0 and h=1.','family_automorphisms':{'normalizer':'a->A*a,b->B*b,c->(B^2/A)*c+E*d,d->D*d; A*B*D!=0','lambda_not_minus1_h0':'E=0: Gm^3','lambda_minus1_h0':'E arbitrary: Gm^3 semidirect Ga','lambda_minus1_h1':'D=B^2/A,E arbitrary: Gm^2 x Ga'},'full_graph_relations':['b*a=-a*b','d*a=-a*d','d*b=i*b*d+(i-1)*a^2','c*a=i*a*c+(i-1)*b^2','c*b=-b*c','c*d=d*c+2*a*b'],'full_graph_automorphisms':'diag(A,B,B^2/A,A^2/B) and simultaneous swap(a,b),swap(c,d): Gm^2 semidirect C2','limitations':['Rank-one binary quadratic line projections, finite base without four independent points, c0 and other global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: rank-two binary line intersection classified completely')
