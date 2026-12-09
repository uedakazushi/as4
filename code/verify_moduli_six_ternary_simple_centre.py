import sympy as s
from itertools import product
"""Exact cyclic reconstruction and tangent checks for two order-six orbits."""
i=s.I
T=range(4) # t=0,u=1,x=2,y=3
def cyc(w):return min(w[i:]+w[:i] for i in range(len(w)))
H={(2,2,3,3):0,(2,3,2,3):2} # zeta=1,Mxy,xy=2. Check sym q=+1.
def coeff(w):
 if w.count(0)==3:return int(w.count(2)+w.count(3)==1)
 if 0 in w:
  if w.count(0)!=1 or w.count(1)!=1 or w.count(2)!=1:return 0
  if w.count(3)!=1:return 0
  rem=tuple(a for a in w if a!=0);return 1+i if cyc(rem)==(1,2,3) else 1-i
 return H.get(cyc(w),0)
pairs=list(product(T,repeat=2))
M=s.Matrix([[coeff(a+b) for a in pairs] for b in pairs])
assert M.rank()==6
def rel(terms):
 return s.Matrix([terms.get(w,0) for w in pairs])
relations=s.Matrix.hstack(
    rel({(2,3):1,(3,2):-i}),
    rel({(0,2):1,(2,0):1}),rel({(0,3):1,(3,0):1}),
    rel({(1,2):1,(2,1):-i,(0,0):(1-i)/2}),
    rel({(1,3):1,(3,1):i,(0,0):(1+i)/2}),
    rel({(1,0):1,(0,1):1,(2,3):1-i}))
assert relations.row_join(M).rank()==6 and relations.rank()==6
swap=[4*(j%4)+j//4 for j in range(16)]
assert (relations+relations[swap,:]).rank()==6
from verify_moduli_nil22_retwists import theta_ranks
from sympy.polys.matrices import DomainMatrix
p=97
R=M[:,list(M.rref()[1])].subs(i,22)
for a in (35,61):
 D=R.copy()
 for j in range(16):D[j,:]*=pow((a,pow(a,-1,p),1,1)[j%4],-1,p)
 assert theta_ranks(DomainMatrix.from_Matrix(D).convert_to(s.GF(p)))==(44,45)

print("PASS exact six Ore relations, symmetric rank six and two tangent ranks mod 97.")
