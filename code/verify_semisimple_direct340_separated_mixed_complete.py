"""Verify the lower-rank inverse-cyclic equations and the rank-three Schur scalar."""

from itertools import product

import sympy as sp


def cyclic(m):
    return {sp.factor(m[2*i+j,2*k+l]-m[2*l+i,2*j+k]) for i,j,k,l in product(range(2),repeat=4)}


def main():
    a,b,c,d = sp.symbols("a b c d")
    f = sp.Matrix([[0,a,-a,b],[a,c,-b,d],[-a,-b,-c,-d],[b,d,-d,0]])
    e0,e1 = sp.eye(2).col(0),sp.eye(2).col(1)
    for singular,expected in [(e0*e0.T,[b*(2*a*d-b*c),b*d*(b-c)]),
                              (e0*e1.T,[2*b*d**2,b*d*(b-c)])]:
        g = -sp.kronecker_product(sp.eye(2), singular)[:,[0,2,1,3]]
        equations = cyclic(g.T*f.adjugate()*g)
        assert equations == {0} | {sp.factor(s*q) for q in expected for s in (1,-1)}
        assert all(g.T*sp.eye(4).col(i) == sp.zeros(4,1) for i in (1,3))
        assert f.subs(d,0)*sp.eye(4).col(3) == b*sp.eye(4).col(0)
    two = f[:,[1,3]]
    minors = {sp.factor(two[list(indices),:].det()) for indices in __import__("itertools").combinations(range(4),2)}
    assert -d**2 in minors or d**2 in minors
    assert any(sp.expand(m.subs(d,0)) in (b**2,-b**2) for m in minors)
    p = sp.eye(4).col(2)
    adj = f.adjugate()*p
    assert adj.applyfunc(sp.factor) == sp.Matrix([b*d*(b-c),b*(2*a*d-b**2),b*(2*a*d-b*c),a*b*(b-c)])
    special = f.subs({c:b,d:b**2/(2*a)})
    sol = sp.Matrix([0,-1/(2*b),-1/(2*b),0])
    assert (special*sol-p).applyfunc(sp.cancel) == sp.zeros(4,1) and sol.dot(p) == -1/(2*b)
    l,m,n,o,r = sp.symbols("l m n o r")
    t,s = sp.Matrix([l,m,n,o]),sp.eye(4).col(1)
    eq = cyclic(t*t.T+r*s*s.T)
    expected = [m**2-n**2+r,l*o-m*n,l*(m-n),o*(m-n)]
    assert eq == {0} | {sp.factor(s*x) for x in expected for s in (-1,1)}
    print("PASS separated mixed degeneracies: both singular pairs, rank-three kernels and residual cyclic Schur equations")


if __name__ == "__main__":
    main()
