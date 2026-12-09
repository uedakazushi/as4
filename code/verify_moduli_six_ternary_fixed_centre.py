"""Order-six rank-three full flat cover with fixed central weight."""
from itertools import product
import sympy as s

A,a,k,B,n,S,d,E,F,G,z,e,C,D,P,Q=s.symbols("A a k B n S d E F G zeta eta C D P Q")
# Coefficients before symmetrising adjacent horizontal words.
zero=[(0,0),(0,1),(1,1),(2,3),(3,2)]
plus=[(0,2),(1,2),(2,1),(3,3)]
minus=[(0,3),(1,3),(3,1),(2,2)]
Z=s.Matrix([[A,a,k,B,B],[a,k,n,S+d,S-d],[k,n,E,F,F],
            [B,S+d,F,G+z,G-z],[B,S-d,F,G-z,G+z]])
T=s.Matrix([[B,S-d,S+d,C],[S+d,F+2*e,F,P],[S-d,F,F+2*e,P],[D,Q,Q,G-z]])
def pair(a,b):
    return (a,b) if b else (b,a)
def coef(w):
    a,b=pair(*w[:2]),pair(*w[2:])
    for rows,cols,data in ((zero,zero,Z),(plus,minus,T),(minus,plus,T.T)):
        if a in rows and b in cols:
            return data[rows.index(a),cols.index(b)]
    return 0
for w in product(range(4),repeat=4):
    assert coef(w)==coef(w[1:]+w[:1])
    if w[0]==0:
        assert coef(w)==coef((w[1],0,*w[2:]))
h=s.Matrix([[1,1],[1,-1]])/2
L=s.diag(1,h,1)
M=s.diag(1,1,1,h)
assert M*Z*M.T==s.Matrix([[A,a,k,B,0],[a,k,n,S,d],[k,n,E,F,0],
                           [B,S,F,G,0],[0,d,0,0,z]])
assert L*T*L.T==s.Matrix([[B,S,-d,C],[S,F+e,0,P],[d,0,e,0],[D,Q,0,G-z]])

a0,a3,b0,b1=s.symbols("a0 a3 b0 b1",nonzero=True)
def test_factors():
    a0=(b0**2-d**2/e)/a3
    a1=b0*b1/a3
    a2=(b1**2-e)/a3
    assert s.expand((a0*a3+d**2/e)*(a2*a3+e)-(a1*a3)**2)==0
    K=a0*a2-a1**2
    assert s.cancel(K.subs({b0:0,b1:0})*a3**2-d**2)==0
test_factors()
W=a0*a3+d**2/e
a1=S/a3
a2=(S**2/W-e)/a3
K=s.cancel(a0*a2-a1**2)
eq=s.cancel((e*a0*a3+d**2)*(a3**2*K-d**2)-e*C*D*K)
assert s.factor(eq.subs(e,0))==-d**2*(S**2+d**2)
assert s.factor(eq.diff(S).subs(e,0))==-2*S*d**2
v=s.symbols("v")
eq=S**2-(v**2*a*S+d**2/e)*(v**2*n*S+e)
assert s.expand(eq.subs(v,0))==S**2-d**2 and eq.diff(S).subs(v,0)==2*S
print("PASS all cyclic/central words, full symmetric blocks, both boundary Jacobians.")
