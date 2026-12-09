"""Companion eigenpoint scheme and native four-nil cyclic tensor on the regular mixed stratum."""
from functools import reduce
from itertools import combinations, product
from operator import mul

import sympy as sp


def companion():
    z = sp.Symbol("z")
    p0,p1,p2,p3 = sp.symbols("p0:4")
    T = sp.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[-p0,-p1,-p2,-p3]])
    x0,x1,x2,x3 = sp.symbols("x0:4")
    x=sp.Matrix([x0,x1,x2,x3])
    minors=[(x[a]*(T*x)[b]-x[b]*(T*x)[a]).expand() for a,b in combinations(range(4),2)]
    subs={x0:1,x1:z,x2:z**2,x3:z**3}
    poly=z**4+p3*z**3+p2*z**2+p1*z+p0
    assert [sp.expand(m.subs(subs)) for m in minors]==[
        0,0,-poly,0,sp.expand(-z*poly),sp.expand(-z**2*poly)]


def sample():
    i=sp.I
    u=sp.Symbol("u")
    edges=list(combinations(range(4),2))
    weights=dict(zip(edges,(3,2,sp.Rational(1,6),i/2,-6*i,i)))
    words=list(product(range(4),repeat=4))
    def rotation(w):
        return w[1:]+w[:1]
    def smallest(w):
        return min(w[j:]+w[:j] for j in range(4))
    necklaces={smallest(w) for w in words if all(w[j]!=w[(j+1)%4] for j in range(4))}
    assert len(necklaces)==24
    def value(w):
        if len(set(w))==4:
            return reduce(mul,(weights[w[b],w[a]] for a,b in combinations(range(4),2) if w[a]>w[b]),sp.S.One)
        return u if w in ((2,3,2,3),(3,2,3,2)) else sp.S.Zero
    assert all(sp.expand(value(w)-value(rotation(w)))==0 for w in words)
    basis=[(edge,1) for edge in edges]+[(edge,-1) for edge in edges]
    C=sp.Matrix([[sp.expand(value(a+b)+sg*value(a+b[::-1])+eps*value(a[::-1]+b)
                             +eps*sg*value(a[::-1]+b[::-1])) for b,sg in basis] for a,eps in basis])
    assert C==C.T
    cross=C[:6,6:]
    assert not cross.det().free_symbols and cross.det()!=0
    s=C[:6,:6]
    d=sp.factor(s.det())
    assert not d.free_symbols and d!=0
    assert (C[6:,6:]-cross.T*s.inv()*cross).applyfunc(sp.expand)==sp.zeros(6)
    assert all(value((1,0)+w)==3*value((0,1)+w) for w in product(range(4),repeat=2))
    assert value((0,1,2,3)) and value((0,1,3,2))
    assert value((2,3,2,3))==u


if __name__=="__main__":
    companion()
    sample()
    print("PASS cyclic mixed block, companion eigenpoint scheme and a non-quantum four-eigenline deformation at every coefficient")
