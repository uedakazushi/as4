"""The five lifts supported on the complementary plane, including both Jordan lifts."""
from itertools import combinations_with_replacement, product

import sympy as sp

from verify_scalar_minus_one_odd_three_eigenvalues import EPS, J, mu, nu

cross = list(product(range(2), (2, 3)))
pure = [(2, 2), (2, 3), (3, 3)]
sympairs = cross+pure
basis = [(-1, 0, 1)]+[(sign, v, w) for sign in (1, -1) for v, w in cross]
basis += [(1, v, w) for v, w in pure]+[(-1, 2, 3)]


def blocks(jordan):
    h = sp.Symbol("h")
    coeff = sp.symbols("a:9")
    S = sp.Matrix(4, 4, lambda i, j: coeff[3*(i//2+j//2)+i%2+j%2])
    B = sp.Matrix(4, 3, sp.symbols("b:12"))
    D = sp.zeros(3)
    for (v, w), value in zip(combinations_with_replacement(range(3), 2), sp.symbols("d:6")):
        D[v, w] = D[w, v] = value
    G = (S+h*J).row_join(B).col_join(B.T.row_join(D))
    T = sp.diag(0, 0, 1, 1) if jordan else sp.diag(0, 0, mu, nu)
    if jordan:
        T[2, 3] = 1
    K = sp.diag(T[2:, 2:], T[2:, 2:])

    def symmetric(x, y, z, w):
        left, right = tuple(sorted((x, y))), tuple(sorted((z, w)))
        if left not in sympairs or right not in sympairs:
            return 0
        return G[sympairs.index(left), sympairs.index(right)]

    def signature(word):
        if len(set(word)) != 4:
            return 0
        return (-1)**sum(word[i] > word[j] for i in range(4) for j in range(i+1, 4))

    def tensor(x, y, z, w):
        word = (x, y, z, w)
        odd = sum((-1)**idx*T[word[idx], f]*signature(word[:idx]+(f,)+word[idx+1:])
                  for idx, f in product(range(4), repeat=2))
        return sp.expand(symmetric(x,y,z,w)+symmetric(x,w,y,z)-symmetric(x,z,y,w)+odd)

    W = sp.zeros(13)
    for row, (s1, x, y) in enumerate(basis):
        for col, (s2, z, w) in enumerate(basis):
            W[row, col] = sp.expand((tensor(x,y,z,w)+s1*tensor(y,x,z,w)+
                                     s2*tensor(x,y,w,z)+s1*s2*tensor(y,x,w,z))/4)
    assert W == W.T
    assert W[0, 12] == -2*h
    assert list(W[0, 9:12]) == ([-2, 0, 0] if jordan else [0, mu-nu, 0])
    assert W[1:9, 1:9] == (S+h*J).row_join(K*J).col_join((J*K.T).row_join(S-h*J))
    assert W[1:5, 9:12] == B and W[5:9, 9:12].is_zero_matrix
    assert W[9:12, 9:12] == D
    assert W[12, 12] == D[1, 1]-D[0, 2]
    if jordan:
        return
    for v in range(2):
        assert W[5+2*v, 12] == B[2*v+1, 0]-B[2*v, 1]
        assert W[6+2*v, 12] == B[2*v+1, 1]-B[2*v, 2]
    cut = {h: 0, **{v: 0 for v in B}, **{D[x,y]: 0 for x,y in [(0,0),(0,2),(2,2),(1,1)]}}
    alpha, beta = sp.symbols("alpha beta")
    cut.update({D[0,1]: (mu-nu)*alpha, D[1,2]: (mu-nu)*beta})
    pivot = W.subs(cut).extract([0, 9, 10, 11], [0, 9, 10, 11])
    uv = sp.Matrix([1, alpha, 0, beta])
    pq = sp.Matrix([0, 0, 1, 0])
    assert pivot == (mu-nu)*(uv*pq.T+pq*uv.T)
    assert W.subs(cut)[12, :].is_zero_matrix


if __name__ == "__main__":
    for is_jordan in (False, True):
        blocks(is_jordan)
    print("PASS: native cyclic blocks, curvature kernel, complementary rank obstruction and all binary tails")
