"""Ranks of the odd operator and the universal central lifts of a binary exterior plane."""
from itertools import combinations,product

import sympy as sp

from verify_scalar_minus_four_commutators import mixed_tensor


def jordan_image():
    x=sp.symbols('x:4')
    pairs=tuple(combinations(range(4),2))
    one=sp.eye(4)
    blocks=[
        sp.diag(0,0,1,3),
        sp.diag(0,0,sp.Matrix([[1,1],[0,1]])),
        sp.diag(sp.Matrix([[0,1],[0,0]]),0,1),
        sp.diag(sp.Matrix([[0,1,0],[0,0,1],[0,0,0]]),0),
    ]
    indices=tuple((i,j) for i in range(4) for j in range(i,4))
    for T in blocks:
        v=T.T*sp.Matrix(x)
        forms=[sp.Poly(x[j]*v[i]-x[i]*v[j],*x) for i,j in pairs]
        M=sp.Matrix([[f.coeff_monomial(x[i]*x[j]) for f in forms] for i,j in indices])
        assert M.rank()==5
        w=M.nullspace()[0]
        assert w[0]*w[5]-w[1]*w[4]+w[2]*w[3]==0
    mu,nu=sp.symbols('mu nu')
    words=mixed_tensor(sp.diag(0,0,mu,nu))
    alternating=lambda w: words[w]-words[(w[1],w[0],w[2],w[3])]
    assert sp.expand(alternating((0,1,2,3)))==2*(mu-nu)
    assert not any(alternating((2,3,k,l)) for k,l in product(range(4),repeat=2))


def cyclic_lift():
    alpha,beta,volume=sp.symbols('alpha beta volume')
    mix=sp.Matrix(4,4,lambda i,j:sp.Symbol(f'b{min(i,j)}{max(i,j)}'))
    def original(w):
        if sum(i<2 for i in w)!=2:return 0
        for r in range(4):
            a,b,c,d=w[r:]+w[:r]
            if a<2 and b<2 and c>=2 and d>=2:
                return volume*(b-a)*int(c!=d)
        for r in range(4):
            a,b,c,d=w[r:]+w[:r]
            if a<2 and c<2:return mix[2*a+b-2,2*c+d-2]
        raise AssertionError
    def lift(w):
        return original(w)+volume*(alpha*int(w.count(2)==3 and w.count(3)==1)
                                  +beta*int(w.count(3)==3 and w.count(2)==1))
    def project(pair):
        return {(2,2):(alpha,(0,1)),(3,3):(beta,(0,1))}.get(pair,(1,pair))
    for w in product(range(4),repeat=4):
        c,v=project(w[:2]);d,u=project(w[2:])
        assert sp.expand(lift(w)-c*d*original(v+u))==0
        assert lift(w)==lift(w[1:]+w[:1])
        # The new tensor is obtained by pulling the old two-two form back
        # along p² -> alpha*xy and q² -> beta*xy.
        assert lift((0,1)+w[:2])==lift(w[:2]+(0,1))
    # The mixed opposite-order pairing is nonsingular for every nonzero volume.
    mixed_pairs=tuple(product(range(2),range(2,4)))
    G=sp.Matrix([[original((u,s,t,v)) for v,t in mixed_pairs] for u,s in mixed_pairs])
    assert sp.expand(G.det()-volume**4)==0


if __name__=='__main__':
    jordan_image()
    cyclic_lift()
    print('PASS. Four rank-five Jordan patterns, central lift on all cyclic words, mixed determinant.')
