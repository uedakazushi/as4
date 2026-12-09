"""Rank equations and native generic degree five on both zero-cross-pairing families."""
from itertools import product

import sympy as sp

from exact_multivariate_hilbert import FractionField, hilbert
from verify_scalar_minus_zero_rank_five_complement_pure import J, cross

D = sp.diag(1,-1)


def graph(X,Y,Z,r):
    K = sp.diag(1,r,1,r)
    W = sp.Matrix([[0,1-r],[r-1,0]])
    M = sp.Matrix(4,4,lambda i,j: ((X,Y),(Z,-X))[i%2][j%2][i//2,j//2])
    adjusted = M-sp.kronecker_product(D,W)
    assert all(sp.cancel(e)==0 for e in adjusted*K*M-r*K)
    G = (J*adjusted*(K*J).inv()).applyfunc(sp.factor)
    assert all(sp.cancel(e)==0 for e in G-adjusted.T*K.inv())
    return G


def relation_columns(G):
    C = sp.zeros(16,6)
    for ix,(v,w) in enumerate(cross):
        for j in range(4):
            C[4*v+w,j] = int(ix==j)+G[ix,j]
            C[4*w+v,j] = int(ix==j)-G[ix,j]
    C[1,4] = C[4,5] = 2
    for v,w in product((2,3),repeat=2):
        C[4*v+w,4] = 1
        C[4*v+w,5] = 1 if v==w else -1
    return C


def degree_five(G,variables):
    C = relation_columns(G)
    field = FractionField(variables)
    rels = [[(i//4,i%4,field.from_sympy(C[i,j])) for i in range(16) if C[i,j]]
            for j in range(6)]
    assert hilbert(rels,field,5)[0] == [1,4,10,20,35,56]


def run():
    r,u,a,b,c,v = sp.symbols("r u a b c v")
    delta = 1-r
    xx = sp.Matrix([[a,b],[c,-a]])
    lam = a**2+b*c
    yy = r*delta*D/(1+r)+u*xx
    zz = -delta*D/(1+r)+v*xx
    for value,k in ((xx*yy-r*yy*xx+r*delta*D*xx,u),
                    (zz*xx-r*xx*zz+delta*D*xx,v)):
        assert all(sp.cancel(e)==0 for e in value-delta*(k*lam+2*r*a/(1+r))*sp.eye(2))
    t = 2*r/((1+r)*(1+u**2))
    generic = t*sp.Matrix([[-u,1],[1,u]])
    G = graph(generic, r*delta*D/(1+r)+u*generic,-delta*D/(1+r)+u*generic,r)
    degree_five(G,[r,u])

    N = a*sp.Matrix([[0,1],[1,0]])
    degree_five(graph(a*D,D+N,-D+N,-1),[a])
    for pos, start in [((0,1),2),((1,0),0)]:
        N = sp.zeros(2)
        N[pos] = u
        G = graph(sp.zeros(2),-r*D+N,-D+N,r)
        cols = G[:,start:start+2]
        H = cols[start:start+2,:]
        assert H.trace()==0 and H.det()==-1
        assert cols[2-start:4-start,:].is_zero_matrix


if __name__ == "__main__":
    run()
    print("PASS: exhaustive reduced charts, both generic degree-five dimensions, triangular obstruction")
