"""Complete c1 line projections whose binary-quadratic intersection has rank one."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_rankone_binary_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
expected=[('dg_zero',[a*a,a*c,a*d,b*c,b*d],12,153),('dg_r_only',[a*a,a*c,a*d,b*c+b*b,b*d],9,127),('dg_p_only',[a*a,a*c+b*b,a*d,b*c,b*d],7,56),('dg_full',[a*a,a*c+b*b,a*d,b*c,b*d+b*b],6,115)];cases=[]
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
# Exact graph shear: b -> b+h*a, then remove the four ab coefficients.
P,Q,Rr,Ss,h=s.symbols('P Q Rr Ss h');ga={a:a,b:b+h*a,c:c+(-2*h*Rr+2*h*h*P)*a-2*h*P*b,d:d+(-2*h*Ss+2*h*h*Q)*a-2*h*Q*b}
U=[a*a,a*c+P*b*b,a*d+Q*b*b,b*c+Rr*b*b,b*d+Ss*b*b];Unew=[a*a,a*c+P*b*b,a*d+Q*b*b,b*c+(Rr-3*h*P)*b*b,b*d+(Ss-3*h*Q)*b*b];Znew=s.Matrix.hstack(*map(tensor_quad,Unew));rows=list(Znew.subs({P:0,Q:0,Rr:0,Ss:0,h:0}).T.rref()[1]);Zold=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(ga,simultaneous=True)))for v in U]);T=Znew[rows,:].inv()*Zold[rows,:];assert(Znew*T-Zold).applyfunc(s.expand)==s.zeros(16,5);assert s.expand(T.det())==1
# Two immediate projection obstructions.
assert all(v==0 for v in cases[2]['H'])
u=cases[3]['u'];F=cases[3]['F'];assert F[:,10]==s.I*u[3]*tensor_quad(a*a);assert(s.kronecker_product(pi,pi)*F.subs(u[3],0))==s.zeros(4,11)
identity_count=0
for ci in[0,1]:
 case=cases[ci];u=case['u'];rr=case['ring'];Pfs=case['P'];H=case['H'];rec=proof[ci]
 if ci==0:
  Pfs=Pfs+[rr.from_expr(2*u[8]-u[9]-2)];L=[u[0],u[1],u[2],u[3],u[11],u[7]-u[9],u[9]**2-u[6]*u[10]-2];targets=H[:5]+[H[5]-rr.from_expr(2*u[4])]+[rr.from_expr(v*u[4])for v in L]
  F0=case['F'].subs(u[8],u[9]/2);assert F0[:,10]==s.I*u[4]*tensor_quad(a*a);assert s.kronecker_product(pi,pi)*F0.subs(u[4],0)==s.zeros(4,11)
 else:
  L=[u[3],u[5]+u[6]];exps=[tuple(v)for v in rec['powers']];assert[(h,j)for h,j,e in exps]==[(3,1),(3,2),(5,1),(5,2)];targets=[rr.from_expr(L[j-1])*H[h-1]**e for h,j,e in exps]+[H[j]**2 for j in[0,1,3,5]];F0=case['F'].subs({u[3]:0,u[5]:-u[6]},simultaneous=True);assert s.kronecker_product(pi,pi)*F0==s.zeros(4,11)
 W=rec['witness'];assert len(W)==len(Pfs)and all(len(row)==len(targets)for row in W)
 for j,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(Pfs,W)),rr.zero)==target
 identity_count+=len(targets);print('UNIVERSAL_MEMBERSHIPS_PASS',rec['name'],len(targets),flush=True)
assert identity_count==21
rec=proof[0];u=s.symbols('u:12');eta=s.symbols('eta');sub=dict.fromkeys(u,0)|{u[4]:1,u[5]:eta,u[6]:1,u[8]:1,u[10]:-2};C=s.Matrix(rec['C']);D=s.diag(*([1]*5+[s.I]*6));Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in rec['U']]);Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);CM=C.subs(sub,simultaneous=True);F=(Z*D*CM*D).applyfunc(s.expand)
piv=[4*j+i for j in range(4)for i in range(j)];cols=list(F[piv,:].subs(eta,0).rref()[1]);H=F[piv,cols];print('SOURCE_PIVOT',cols,s.factor(H.det()),flush=True);assert not H.det().has(eta);R=(F[:,cols]*H.inv()).applyfunc(s.expand);assert R[piv,:]==s.eye(6)and(F-R*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
rules={divmod(j,4):{divmod(k,4):-R[k,i]for k in range(16)if k!=j and R[k,i]!=0}for i,j in enumerate(piv)};assert all(v<w for w,vs in rules.items()for v in vs)
@lru_cache(None)
def nf(w):
 for j in range(len(w)-1):
  if w[j:j+2]in rules:
   out={}
   for v,c0 in rules[w[j:j+2]].items():
    for v2,c1 in nf(w[:j]+v+w[j+2:]).items():out[v2]=s.expand(out.get(v2,0)+c0*c1)
   return {v:c0 for v,c0 in out.items()if c0!=0}
 return {w:s.S.One}
for i,j,l in combinations(range(4),3):
 word=(l,j,i);out={}
 for side,sign in[(0,1),(1,-1)]:
  for w,c0 in rules[word[side:side+2]].items():
   for v,c1 in nf(word[:side]+w+word[side+2:]).items():out[v]=s.expand(out.get(v,0)+sign*c0*c1)
 assert all(v==0 for v in out.values()),out
print('PBW_ALL_ETA_PASS',flush=True)
W=Z*D*CM*D*Z.T;flatten=s.Matrix(4,64,list(W));cs=list(flatten.subs(eta,0).rref()[1]);print('FLATTEN_COLS',cs,'DET',s.factor(flatten[:,cs].det()),flush=True);assert not flatten[:,cs].det().has(eta)and flatten[:,cs].det()!=0
assert [s.expand(s.sympify(v).subs(sub,simultaneous=True))for v in rec['H']]==[0,0,0,0,0,2];assert all(s.expand(s.sympify(v).subs(sub,simultaneous=True))==0 for v in rec['pfaffians'])
# Full projection stabilizer and normalized top action, before imposing determinant S=-2.
sd=dict.fromkeys(u,0)|{u[4]:u[4],u[5]:u[5],u[6]:u[6],u[7]:u[9],u[8]:1+u[9]/2,u[9]:u[9],u[10]:u[10]};CN=C.subs(sd,simultaneous=True)
A,B,z,x,y,v,t=s.symbols('A B z x y v t');G=s.Matrix([[A,z,0,0],[0,B,0,0],[0,0,x,y],[0,0,v,t]]);G2=s.kronecker_product(G,G);rows=list(Zs.T.rref()[1]);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[[4*a+b for a,b in combinations(range(4),2)],:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);TT=s.diag(PS,PK);norm=A*B*(x*t-y*v);Cnew=TT*CN*TT.T/norm

SM=s.Matrix([[x,y],[v,t]])*s.Matrix([[u[6],u[9]],[u[9],u[10]]])*s.Matrix([[x,v],[y,t]])/(x*t-y*v)
expected=dict.fromkeys(u,0)|{u[4]:A*u[4]/B,u[5]:A*u[5]/B,u[6]:SM[0,0],u[7]:SM[0,1],u[8]:1+SM[0,1]/2,u[9]:SM[0,1],u[10]:SM[1,1]}
assert(Cnew-C.subs(expected,simultaneous=True)).applyfunc(s.cancel)==s.zeros(11)
print('FULL_NORMALIZER_ACTION_PASS',flush=True)
# Proposed stabilizer of the fixed S=diag(1,-2).
GG=G.subs({B:A,v:2*y,t:x});GG2=s.kronecker_product(GG,GG);PSS=Zs[rows,:].inv()*(GG2*Zs)[rows,:];PKK=(GG2*Km)[[4*a+b for a,b in combinations(range(4),2)],:];TT=s.diag(PSS,PKK);assert(TT*CM*TT.T-A*A*(x*x-2*y*y)*CM).applyfunc(s.expand)==s.zeros(11)
print('ALL_AUTOMORPHISMS_SUFFICIENT_PASS',flush=True)

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All scalar Nakayama +/-i c1 line projections with U intersect Sym^2(L) spanned by a square.','projection_orbits':4,'identity_count':21,'classification':'One affine-line family, parameter eta is an exact ordinary isomorphism invariant.','canonical_coefficients':'u4=1,u5=eta,u6=1,u8=1,u10=-2; all others zero','regularity':'All-parameter quadratic PBW; source pivot determinant -2; top 1|3 flattening determinant1 on columns2,3,11,27; H5=2 ensures middle rank6. Koszul dual is Frobenius with degrees1,4,6,4,1.','full_normalizer':'a->Aa,b->z*a+B*b,(c,d)->M(c,d); top scaleABdetM; u4,u5 scaleA/B and S->MSM^t/detM','automorphisms':'a->Aa,b->z*a+A*b,c->x*c+2*y*d,d->y*c+x*d; A*(x^2-2*y^2)!=0. Gm^3 x Ga for every eta.','limitations':['Finite base without four independent points, c0 and other global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: rank-one binary line intersection classified completely')
