import json,sympy as s,sys
from itertools import combinations
from functools import lru_cache
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
cases=json.load(open('work/302_line_k3.json'));lam,h=s.symbols('lam h');M=lam*(1+s.I)+1;N=lam*(1+s.I)+s.I;k=M/N
for name,ix,sub,rules in [('nd_one',1,{3:s.Rational(1,2),5:lam,6:1,7:h},{(1,0):{(0,1):k},(2,0):{(0,2):-1},(2,1):{(1,2):s.I},(3,0):{(0,3):-s.I/k,(1,1):-2*s.I*lam/M,(0,2):2*h/M},(3,1):{(1,3):k,(1,2):2*h/N},(3,2):{(2,3):1}}),('nd_full',3,{4:-1,5:1},{(1,0):{(0,1):-1},(2,0):{(0,2):-1},(2,1):{(1,2):s.I,(0,0):s.I-1},(3,0):{(0,3):s.I,(1,1):s.I-1},(3,1):{(1,3):-1},(3,2):{(2,3):1,(0,1):2}})]:
 rec=cases[ix];u=s.symbols('u:'+str(rec['kernel_dimension']));sd=dict.fromkeys(u,0)|{u[j]:v for j,v in sub.items()};C=s.Matrix(rec['C']);CM=C.subs(sd,simultaneous=True);Zs=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in rec['U']]);Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);D=s.diag(*([1]*5+[s.I]*6));F=Z*D*CM*D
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
  G=s.diag(A,B,Cc,Dd);G[3,2]=E;T=action(G);hn=(Dd*h+E*(lam+1))/Cc;diff=(T*CM*T.T/(A*B*Cc*Dd)-CM.subs(h,hn)).applyfunc(s.cancel);print('ACTION_NONZERO',[(j,l,v)for j,row in enumerate(diff.tolist())for l,v in enumerate(row)if v],flush=True);assert diff==s.zeros(11)
 else:
  G=s.diag(A,B,Cc,A*A/B);T=action(G);assert(T*CM*T.T/(A*A*B*B)-CM).applyfunc(s.cancel)==s.zeros(11);G=s.zeros(4)
  for j in range(4):G[j^1,j]=1
  T=action(G);assert(T*CM*T.T+CM)==s.zeros(11)
 print(name,'ALL_ORE_RELATIONS_OVERLAPS_AND_ACTIONS_PASS',flush=True)
