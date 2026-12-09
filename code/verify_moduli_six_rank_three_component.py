"""Cyclic assembly and two Schur complements in the order-six deformation."""
from itertools import product
import sympy as sp

A,B,e,f,z,C=sp.symbols("A B e f z C", nonzero=True)
k=z**2/e
d=z*f/e
E=e+k**2/A
v=k*B/A
s=B**2/A+f**2/e
r=B**2/A-f**2/e
left=sp.Matrix([[A,0,k,B,B],[0,k,z,d,-d],[k,z,E,v+f,v-f],
                [B,d,v+f,s,r],[B,-d,v-f,r,s]])
pivot=[0,2]
assert all(sp.cancel(n)==0 for n in left-left[:,pivot]*left[pivot,pivot].inv()*left[pivot,:])
be=v+f-d**2/B
ga=v-f-d**2/B
assert sp.expand(be*ga-(B/(A*e)-f**2/(B*e**2))**2*z**4+f**2)==0

# On the open alpha beta != 0 replace gamma by alpha**2/beta.
a,b,d,D=sp.symbols("alpha beta d D", nonzero=True)
g=a**2/b
p=-(a+g)/(a-g)*d/B
q=(a+b)/(a-b)*d/B
L=1/B+(q+d/B)*(p-d/B)/a
right=sp.Matrix([[B,-d,d,C],
                 [d,a-d**2/B,b+d**2/B,p*C],
                 [-d,g+d**2/B,a-d**2/B,p*C],
                 [D,q*D,q*D,C*D*L]])
assert all(sp.cancel(n)==0 for n in right-right[:,:2]*right[:2,:2].inv()*right[:2,:])

# Verify the cyclic tensor and central t before imposing expressions.
A,B,k,z,e,d,v,f,s,r,h,C,D,P,Q=sp.symbols("A B k z e d v f s r h C D P Q")
left=sp.Matrix([[A,0,k,B,B],[0,k,z,d,-d],[k,z,e,v+f,v-f],
                [B,d,v+f,s,r],[B,-d,v-f,r,s]])
right=sp.Matrix([[B,-d,d,C],[d,h,v+f,P],[-d,v-f,h,P],[D,Q,Q,r]])
zero=[(0,0),(0,1),(1,1),(2,3),(3,2)]
plus=[(0,2),(1,2),(2,1),(3,3)]
minus=[(0,3),(1,3),(3,1),(2,2)]
def pair(a,b):
    return (b,a) if b==0 else (a,b)
def coefficient(w):
    a,b=pair(*w[:2]),pair(*w[2:])
    for u,v,M in [(zero,zero,left),(plus,minus,right),(minus,plus,right.T)]:
        if a in u and b in v:
            return M[u.index(a),v.index(b)]
    return 0
for w in product(range(4),repeat=4):
    assert coefficient(w)==coefficient(w[1:]+w[:1])
    if w[0]==0:
        assert coefficient(w)==coefficient((w[1],0,*w[2:]))
print("PASS two universal Schur complements and all 256 cyclic/central words.")
