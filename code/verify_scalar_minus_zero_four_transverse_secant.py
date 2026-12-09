"""The transverse two-by-two central pencils, and their Klein-graded secant twist."""
from itertools import product

import sympy as sp

from verify_scalar_minus_zero_four_central_binary import J, basis, partial


def pencil_identities():
    a, b, c, d, lam = sp.symbols("a b c d lam", nonzero=True)
    C = sp.diag(a, b, c, d)
    D, plus, minus = basis
    N = J * C
    assert N**2 == (a*d+b*c)/2*sp.eye(4) + (a*d-b*c)/2*sp.kronecker_product(D, D)
    assert plus*minus-minus*plus == D
    coeffs = sp.symbols("l:4")
    L = sum((coeffs[i*2+j]*sp.kronecker_product(v, w)
             for i, v in enumerate((plus, minus)) for j, w in enumerate((plus, minus))), sp.zeros(4))
    H = J * L
    assert H.is_diagonal()
    t, u = sp.symbols("t u")
    H = sp.diag(t*a, u*b, u*c, t*d)
    assert J*H*N == N*J*H and partial(H+lam*J) == H-lam*J
    assert (J*H)**2 == sp.diag(a*d*t**2, b*c*u**2, b*c*u**2, a*d*t**2)
    degrees = [(0, 0), (1, 0), (0, 1), (1, 1)]
    chi = lambda g, h: (-1)**(g[0]*h[1])
    def weight(word):
        return sp.prod(chi(degrees[i], degrees[j]) for k, i in enumerate(word) for j in word[k+1:])
    def top(word):
        for _ in range(4):
            i, j, k, l = word
            if i < 2 and j >= 2 and k < 2 and l >= 2:
                return (H + lam*J)[2*i+j-2, 2*k+l-2]
            if i < 2 and j < 2 and k >= 2 and l >= 2:
                return C[2*i+k-2, 2*j+l-2]
            word = word[1:]+word[:1]
        return sp.Symbol("p"+str(word[0])) if len(set(word)) == 1 else 0
    for word in product(range(4), repeat=4):
        value = weight(word)*top(word)
        assert value == weight(word[::-1])*top(word[::-1])
        turn = word[1:]+word[:1]
        assert value == weight(turn)*top(turn)
    S = sp.diag(*(chi(g, h) for g in degrees[:2] for h in degrees[2:]))
    T = sp.diag(*(chi(h, g) for g in degrees[:2] for h in degrees[2:]))
    graph = S*(H+lam*J)*C.inv()*T
    for pair, root, prod_cd in (([0, 3], t, a*d), ([1, 2], u, b*c)):
        part = graph.extract(pair, pair)
        assert part[0, 1] != 0 and part[1, 0] != 0
        assert sp.trace(part) == 0
        assert sp.expand(part.det() + root**2 - lam**2/prod_cd) == 0


if __name__ == "__main__":
    pencil_identities()
    print("PASS: two native central pencils, all word signs, exact Klein secant after twisting")
