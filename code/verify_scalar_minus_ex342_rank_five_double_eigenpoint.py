"""Native leading cyclic word, mixed odd determinant and Jordan-graph obstruction."""
from itertools import product

import sympy as sp


def verify():
    g, gamma, l, delta = sp.symbols('g gamma l delta')
    flip = sp.Matrix([[0, 1], [1, 0]])
    eps = sp.Matrix([[0, 1], [-1, 0]])
    J = sp.kronecker_product(eps, eps)
    L = sp.Matrix([[g, 1], [-1, 0]])
    H = sp.kronecker_product(L.T, flip)
    C = J*H.T
    root = sp.Matrix([[1, 0], [g, 1]])
    assert C == sp.kronecker_product(root, sp.diag(-1, 1))
    assert J*H*C == -sp.eye(4)
    assert sp.factor((2*gamma*J+H.T-H).det() - 16*(1-gamma**2)**2) == 0
    nil = sp.Matrix([[0, 0], [1, 0]])
    assert C**2 == sp.eye(4)+2*g*sp.kronecker_product(nil, sp.eye(2))
    # Distinct graph eigenvalues off gamma=0 and delta=0; determinant roots use d=gamma^2-1.
    scalars = [i*(gamma+j*delta) for i, j in product((1, -1), repeat=2)]
    vandermonde = sp.prod(a-b for n, a in enumerate(scalars) for b in scalars[n+1:])
    assert sp.rem(vandermonde+64*delta**2*gamma**2, delta**2-gamma**2+1, delta) == 0
    a, b, c = sp.symbols('a b c')
    x = sp.Matrix([[a, b], [c, -a]])
    assert x*nil-nil*x == sp.Matrix([[b, 0], [-2*a, -b]])


if __name__ == '__main__':
    verify()
    print('PASS. Jordan factor of native cross matrix, exact odd determinant, graph eigenvalue collisions and nil centralizer.')
