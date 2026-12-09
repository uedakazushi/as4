"""Check the Schur, signed-twist and Ore identities from the original tensors."""

from functools import cache
from itertools import product

import sympy as sp

from verify_semisimple_direct330_balanced_involution22 import J, kron


def zero(m):
    assert m.applyfunc(sp.expand) == sp.zeros(*m.shape)


def sym(a, b, c):
    return sp.Matrix([[a, b], [b, c]])


def schur():
    k = sp.Matrix(2, 2, sp.symbols("k:4"))
    y = sym(*sp.symbols("y:3"))
    ell = k*J*y - y*J*k
    beta = y.det()-k.det()
    fx = (beta*J).row_join(-ell).col_join(ell.T.row_join(-beta*J))
    mid = y.row_join(k).col_join(k.T.row_join(y))
    fy = sp.diag(J, -J)
    zero(fx+mid*fy.inv()*mid.T)
    zero(ell-ell.T)
    k = sym(*sp.symbols("a:3"))
    ell = k*J*y-y*J*k
    assert sp.expand(k[0,0]*ell[1,1] + k[1,1]*ell[0,0] - 2*k[0,1]*ell[0,1]) == 0


def top_tensor(k, y):
    ell = k*J*y-y*J*k
    x = sp.diag(y.det()-k.det(), 1)
    p = sp.diag(1, 0)
    alternating = kron(x,J)+kron(J,y)
    top = {}

    def orbit(word, coeff):
        for _ in range(4):
            assert sp.expand(top.setdefault(word,coeff)-coeff) == 0
            coeff *= -1 if word[-1] < 2 else 1
            word = (word[-1],)+word[:-1]

    for i,j,h,b in product(range(2),repeat=4):
        orbit((i,h,j+2,b+2), J[i,h]*k[j,b]+p[i,h]*ell[j,b])
        orbit((i,j+2,h,b+2), alternating[2*i+j,2*h+b])
        orbit((i,j,h,b), J[i,j]*p[h,b]+p[i,j]*J[h,b])
        orbit((i+2,j+2,h+2,b+2), ell[i,j]*k[h,b]+k[i,j]*ell[h,b])
    return top


def secant():
    a,b,c,d = sp.symbols("a b c d")
    k, y = sp.diag(a,b), sp.diag(c,d)
    ell = a*d-b*c
    top = top_tensor(k,y)
    for w,v in top.items():
        if sp.expand(v) != 0:
            assert sum(i % 2 for i in w) % 2 == 1
    pairs = list(product(range(4), repeat=2))
    basis = {(i,j):sp.eye(16)[:,4*i+j] for i,j in pairs}
    def wedge(i,j):
        return basis[i,j]-basis[j,i]
    def plus(i,j):
        return basis[i,j]+basis[j,i]
    def twist(w):
        return (-1)**sum((i>=2)*(j%2) for n,i in enumerate(w) for j in w[n+1:])
    signed = {w:v*twist(w) for w,v in top.items()}
    assert all(sp.expand(v + signed[(w[-1],)+w[:-1]]) == 0 for w,v in signed.items())
    flat = sp.Matrix([[signed.get(i+j,0) for j in pairs] for i in pairs])
    alt = [wedge(0,1)-ell*wedge(2,3),wedge(1,2)+(d-b)*wedge(0,3),
           wedge(1,3)+(a-c)*wedge(0,2)]
    symm = [basis[0,0]+a*basis[2,2]-b*basis[3,3],plus(1,2)+(d+b)*plus(0,3),
            plus(1,3)-(a+c)*plus(0,2)]
    relations = sp.Matrix.hstack(*alt,*symm)
    # Each relation has its own unit pivot, so no specialization is lost.
    rows = [4*i+j for i,j in [(0,1),(1,2),(1,3),(0,0),(2,1),(3,1)]]
    pivot = relations[rows,:]
    assert abs(pivot.det()) == 4
    zero(flat-relations*pivot.inv()*flat[rows,:])


def tangent():
    q = sp.Symbol("q")
    x,y,z,w = range(4)
    k = sym(0,1,0)
    h = sym(1,q,0)
    top = top_tensor(k,h)
    assert all(sp.expand(v) == 0 or word.count(w)<=1 for word,v in top.items())
    # Displayed Ore moves are checked as the actual six native relations.
    pairs = list(product(range(4), repeat=2))
    basis = {(i,j):sp.eye(16)[:,4*i+j] for i,j in pairs}
    parts = [
        ([(1,(y,x))],[(1,(x,y)),(-2,(z,z))]),
        ([(1,(z,x))],[(-q,(x,z)),(-1,(y,z))]),
        ([(1,(z,y))],[(1-q*q,(x,z)),(-q,(y,z))]),
        ([(1,(w,x))],[(-q,(x,w)),(1,(y,w)),(-1,(x,z))]),
        ([(1,(w,y))],[(q*q-1,(x,w)),(-q,(y,w)),(-1,(z,x)),(q,(x,z))]),
        ([(1,(w,z))],[(-1,(z,w)),(-1,(x,x))])]
    relations = sp.Matrix.hstack(*(sum((coef*basis[word] for coef,word in lhs),sp.zeros(16,1))
                                  -sum((coef*basis[word] for coef,word in rhs),sp.zeros(16,1))
                                  for lhs,rhs in parts))
    rows = [pairs.index(lhs[0][1]) for lhs,_ in parts]
    pivot = relations[rows,:]
    assert pivot.det() == 1
    flat = sp.Matrix([[top.get(i+j,0) for j in pairs] for i in pairs])
    zero(flat-relations*pivot.inv()*flat[rows,:])
    # Verify every degree-three overlap symbolically in q, including w-derivations.
    rules = {lhs[0][1]:rhs for lhs,rhs in parts}
    def merge(total,cf,part):
        for word,v in part.items():
            total[word] = sp.expand(total.get(word,0)+cf*v)
        return {word:v for word,v in total.items() if v!=0}

    def reduce_at(word,pos):
        result = {}
        for c,r in rules[word[pos:pos+2]]:
            result = merge(result,c,normal(word[:pos]+r+word[pos+2:]))
        return result

    @cache
    def normal(word):
        for i in range(len(word)-1):
            if word[i:i+2] in rules:
                return reduce_at(word,i)
        return {word:sp.S.One}

    for triple in ((z,y,x),(w,y,x),(w,z,x),(w,z,y)):
        assert reduce_at(triple,0) == reduce_at(triple,1)


if __name__ == "__main__":
    schur()
    tangent()
    secant()
    print("PASS pure square: signed Schur and cyclicity, every tangent PBW ambiguity, secant CY relations for all parameters")
