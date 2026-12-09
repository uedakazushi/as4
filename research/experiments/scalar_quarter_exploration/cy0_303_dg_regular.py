import json,sympy as s,sys
from functools import lru_cache
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad,Y
rec=json.load(open('work/302_line_k3.json'))[4];u=s.symbols('u:12');eta=s.symbols('eta');sub=dict.fromkeys(u,0)|{u[4]:1,u[5]:eta,u[6]:1,u[8]:1,u[10]:-2};C=s.Matrix(rec['C']);D=s.diag(*([1]*5+[s.I]*6));Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in rec['U']]);Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);CM=C.subs(sub,simultaneous=True);F=(Z*D*CM*D).applyfunc(s.expand)
piv=[4*j+i for j in range(4)for i in range(j)];cols=list(F[piv,:].subs(eta,0).rref()[1]);H=F[piv,cols];print('SOURCE_PIVOT',cols,s.factor(H.det()),flush=True);assert not H.det().has(eta);R=(F[:,cols]*H.inv()).applyfunc(s.expand);assert R[piv,:]==s.eye(6)and(F-R*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
rules={divmod(j,4):{divmod(k,4):-R[k,i]for k in range(16)if k!=j and R[k,i]!=0}for i,j in enumerate(piv)};print('RULES',rules,flush=True);assert all(v<w for w,vs in rules.items()for v in vs)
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
print('H_VALUES',[s.expand(s.sympify(v).subs(sub,simultaneous=True))for v in rec['H']],flush=True)
# Full projection stabilizer and normalized top action, before imposing determinant S=-2.
sd=dict.fromkeys(u,0)|{u[4]:u[4],u[5]:u[5],u[6]:u[6],u[7]:u[9],u[8]:1+u[9]/2,u[9]:u[9],u[10]:u[10]};CN=C.subs(sd,simultaneous=True)
A,B,z,x,y,v,t=s.symbols('A B z x y v t');G=s.Matrix([[A,z,0,0],[0,B,0,0],[0,0,x,y],[0,0,v,t]]);G2=s.kronecker_product(G,G);rows=list(Zs.T.rref()[1]);PS=Zs[rows,:].inv()*(G2*Zs)[rows,:];PK=(G2*Km)[[4*a+b for a,b in combinations(range(4),2)],:];assert(G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);TT=s.diag(PS,PK);norm=A*B*(x*t-y*v);Cnew=TT*CN*TT.T/norm
for j,(k,l)in enumerate(rec['selected_coordinates']):print('ACTION',j,s.factor(Cnew[k,l]),flush=True)
SM=s.Matrix([[x,y],[v,t]])*s.Matrix([[u[6],u[9]],[u[9],u[10]]])*s.Matrix([[x,v],[y,t]])/(x*t-y*v)
expected=dict.fromkeys(u,0)|{u[4]:A*u[4]/B,u[5]:A*u[5]/B,u[6]:SM[0,0],u[7]:SM[0,1],u[8]:1+SM[0,1]/2,u[9]:SM[0,1],u[10]:SM[1,1]}
assert(Cnew-C.subs(expected,simultaneous=True)).applyfunc(s.cancel)==s.zeros(11)
print('FULL_NORMALIZER_ACTION_PASS',flush=True)
# Proposed stabilizer of the fixed S=diag(1,-2).
GG=G.subs({B:A,v:2*y,t:x});GG2=s.kronecker_product(GG,GG);PSS=Zs[rows,:].inv()*(GG2*Zs)[rows,:];PKK=(GG2*Km)[[4*a+b for a,b in combinations(range(4),2)],:];TT=s.diag(PSS,PKK);assert(TT*CM*TT.T-A*A*(x*x-2*y*y)*CM).applyfunc(s.expand)==s.zeros(11)
print('ALL_AUTOMORPHISMS_SUFFICIENT_PASS',flush=True)
