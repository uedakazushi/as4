"""Check the rank-one nilpotent order-three marking over its full coefficient ring."""
from itertools import permutations, product
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_moduli_nil22_retwists import theta_ranks

for spectrum, expected in [
    ((0,0,1,2), {(0,0,1,2)}),
    ((0,1,1,2), {(0,1,1,2), (1,2,0,1), (2,0,1,1)})
]:
    rows={w for w in permutations(spectrum) if w[2]<=w[3] and (w[1]-w[0]-sum(w))%3==0}
    assert rows==expected
    for t,u,x,y in rows:
        if t or u:
            assert (2*u+x+y)%3
            assert sum((2*u+j+k)%3==0 for j,k in [(x,x),(x,y),(y,y)])<=1

def cyc(word):
    return min(word[i:]+word[:i] for i in range(4))

A,B,C,D,f=sp.symbols('A B C D f', nonzero=True)
i=sp.I
E=A*B*f**2/(B**3-A*C*D)
r=C*D/B
s=B**2/A+f**2/E
t_words={(0,0,0):A, (0,2,3):B, (2,2,2):C, (3,3,3):D}
q_words={(1,1,1,1):E, (1,1,2,3):f, (1,1,3,2):-f, (1,2,1,3):i*f,
         (2,2,3,3):r, (2,3,2,3):s}
def phi(w):
    if 0 in w:
        rest=list(w)
        rest.remove(0)
        return t_words.get(tuple(sorted(rest)),0)
    return q_words.get(cyc(w),0)

pairs=list(product(range(4),repeat=2))
flat=sp.Matrix([[phi(a+b) for b in pairs] for a in pairs])
pivots=[(0,0),(1,1),(0,2),(1,2),(0,3),(1,3)]
slots=[pairs.index(a) for a in pivots]
relation=flat[:,slots]
minor=flat[slots,slots]
assert sp.cancel(minor.det()-A*E*B**2*(-f**2))==0
assert all(sp.cancel(x)==0 for x in flat-relation*minor.inv()*relation.T)
sub={A:1,B:1,C:1,D:2,f:1,i:22}
p=97
assert 22**2%p==p-1 and pow(35,3,p)==1
for ww, sign in product((35,61),(-1,1)):
    w=ww
    sub[i]=sign*22
    multiplier=(1,1,w,pow(w,-1,p))
    R=relation.subs(sub)
    for j in range(16):
        R[j,:]*=pow(multiplier[j%4],-1,p)
    dm=DomainMatrix.from_Matrix(R).convert_to(sp.GF(p))
    assert theta_ranks(dm)==(44,43)
print("PASS all marking weights, characteristic-zero rank factorisation, both tangent ranks mod 97.")
