"""The even, U-degree-at-most-two slice for a nonresonant split complement."""
from itertools import combinations, product

import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_pure import J, cross
from verify_scalar_minus_one_odd_three_eigenvalues import EPS


def check_blocks():
    r, m, xi = sp.symbols("r m xi", nonzero=True)
    X, Y, Z, C = sp.symbols("X Y Z C", commutative=False)
    M = sp.Matrix([[X,Y],[Z,-X]])
    adjusted = M-sp.diag(C,-C)
    E = adjusted*sp.diag(1/r,1)*M-sp.diag(1,r)
    expected = [[(X-C)*X+r*Y*Z-r,(X-C)*Y-r*Y*X],
                [Z*X-r*(X-C)*Z,(X-C)*X+Z*Y/r-r]]
    for v,w in product(range(2),repeat=2):
        factor = 1 if (v,w)==(1,1) else r
        assert sp.expand(factor*E[v,w]-expected[v][w]) == 0

    # Contributions to the mixed curvature from the new symmetric pairing.
    a, b, c = sp.symbols("A B C")
    A = sp.Matrix([[a,b],[b,c]])
    z = sp.Matrix([[0,1],[1,0]])
    def symmetric(v,w,y,j):
        v,w=sorted((v,w))
        y,j=sorted((y,j))
        if w < 2 and y >= 2:
            return m*A[v,w]*z[y-2,j-2]
        if j < 2 and v >= 2:
            return m*A[y,j]*z[v-2,w-2]
        return 0
    corr = sp.Matrix([[symmetric(v,j,w,y)-symmetric(v,y,w,j) for y,j in cross]
                      for v,w in cross])
    assert corr == -m*sp.kronecker_product(A,z)
    D = sp.diag(1,-1)
    assert J.inv()*sp.kronecker_product(z,z) == sp.kronecker_product(D,D)
    K = sp.diag(1,r,1,r)
    H = xi*sp.kronecker_product(D,D)
    reduced = H-(xi-r/xi)*sp.kronecker_product(D,D)
    entries = J*reduced*(K*J).inv()
    assert entries == sp.diag(r/xi,-1/xi,-r/xi,1/xi)
    assert sp.factor((xi-r/xi)**2-(1-r)**2) == sp.factor((xi**2-1)*(xi**2-r**2)/xi**2)
    shift=sp.symbols("shift")
    for source in ((0,1),(1,0)):
        aux=sp.zeros(2)
        aux[source]=1
        graph=J*(reduced+sp.kronecker_product(D,shift*aux))*(K*J).inv()
        assert graph[:2,2:].is_zero_matrix and graph[2:,:2].is_zero_matrix
        assert graph[:2,:2] == -graph[2:,2:]
        assert graph.charpoly().all_coeffs()==entries.charpoly().all_coeffs()


def opposite():
    xi, m, y, z = sp.symbols("xi m y z")
    H = -EPS*sp.Matrix([[xi-m,y],[z,m-xi]])*EPS.inv()*sp.diag(1,-1)
    assert H == sp.Matrix([[xi-m,-z],[y,xi-m]])
    for sign in (1,-1):
        det = (sp.eye(2)-sign*H).det().subs(m,2*xi)
        assert sp.expand(det.subs(y*z,1-xi**2)-2*(1+sign*xi)) == 0
    assert H.subs({m:xi+1/xi,y:0,z:0}) == -sp.eye(2)/xi


def odd_obstruction():
    r = sp.Symbol("r")
    weights = [0,0,1,r]
    coords = sp.symbols("X Y P Q")
    def odd(word):
        if len(set(word))!=4:
            return 0
        inv=sum(word[x]>word[y] for x,y in combinations(range(4),2))
        return (-1)**inv*sum((-1)**v*weights[w] for v,w in enumerate(word))
    for d in range(4):
        rest=[x for x in range(4) if x!=d]
        S=sp.Matrix([[sum(coords[v]*odd((v,pair[0],middle,pair[1])) for v in range(4))
                      for pair in [tuple(k for k in rest if k!=excluded) for excluded in rest]]
                     for middle in rest])
        assert S.is_diagonal()
        assert sum(sp.factor(S[j,j]/coords[d]) in (r-1,1-r) for j in range(3)) == 2


if __name__ == "__main__":
    check_blocks()
    opposite()
    odd_obstruction()
    print("PASS: native mixed curvature, four matrix equations, one-sided graphs and odd minors")
