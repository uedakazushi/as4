import json,sympy as s,sys
from itertools import combinations
from functools import lru_cache
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r0=json.load(open('work/301_line_k3.json'))[5];C=s.Matrix(r0['C']);u=s.symbols('u:12');D=s.diag(*([1]*5+[s.I]*6));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in r0['U']],*K);t,p,q,r=s.symbols('t p q r');sub=dict.fromkeys(u,0)|{u[0]:t,u[3]:2*p,u[4]:p,u[5]:q,u[8]:1,u[10]:r};F=(Z*D*C.subs(sub,simultaneous=True)*D).applyfunc(s.expand)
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
 assert all(v==0 for v in out.values()),out
order=[0,1,3,2];R=s.zeros(16,6);piv=[]
for col,(lhs,rhs)in enumerate(rules.items()):
 a,b=(order[v]for v in lhs);piv.append(4*a+b);R[4*a+b,col]=1
 for w,co in rhs.items():a,b=(order[v]for v in w);R[4*a+b,col]-=co
assert R[piv,:]==s.eye(6);assert(F-R*F[piv,:]).applyfunc(s.expand)==s.zeros(16,11)
print('ALL_FOUR_OVERLAPS_AND_FULL_RELATIONS_PASS');print('H',[s.factor(s.sympify(v).subs(sub,simultaneous=True))for v in r0['H']]);print('C',C.subs(sub,simultaneous=True))
