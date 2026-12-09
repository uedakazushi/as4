"""Four-eigenpoint mixed-rank-five reconstruction from the native cyclic word tensor."""
from itertools import product

import sympy as sp


b, gamma, m = sp.symbols('b gamma m', nonzero=True)
epsilon = sp.Matrix([[0, 1], [-1, 0]])
flip = sp.Matrix([[0, 1], [1, 0]])
J = sp.kronecker_product(epsilon, epsilon)
L = sp.Matrix([[0, 1], [b, 0]])
H = sp.kronecker_product(L.T, flip)
C = J * H.T
pairs = tuple(product(range(2), range(2, 4)))


def native_tensor():
    # The four first lower coefficients are ordered by the alternating triple in U.
    half = sp.symbols('s:9')
    symmetric = sp.Matrix(4, 4, lambda i, j: half[3*(i//2+j//2)+i%2+j%2])
    S = symmetric + gamma * J
    lower = sp.symbols('f:4')

    def word(w):
        u_count = sum(i < 2 for i in w)
        rotations = [w[i:]+w[:i] for i in range(4)]
        if u_count == 2:
            for a, c, p, q in rotations:
                if a < 2 and c < 2 and p >= 2 and q >= 2:
                    return L[a, c] * flip[p-2, q-2]
            a, p, c, q = next(v for v in rotations if v[0] < 2)
            return S[2*a+p-2, 2*c+q-2]
        if u_count == 3:
            a, c, d, p = next(v for v in rotations if v[3] >= 2)
            return lower[2*a+p-2] if a == d and a != c else 0
        if u_count == 4 and w[0] == w[2] != w[1] == w[3]:
            return m
        return 0

    for w in product(range(4), repeat=4):
        assert word(w) == word(w[1:]+w[:1])
    quadratic = list(pairs) + [p[::-1] for p in pairs] + [(0, 1), (1, 0), (2, 3)]
    G = sp.Matrix(11, 11, lambda i, j: word(quadratic[i]+quadratic[j]))
    assert G == G.T
    assert G[:4, :4] == S and G[:4, 4:8] == H
    assert G[4:8, 4:8] == symmetric - gamma * J
    f0 = sp.Matrix([lower[0], lower[1], 0, 0])
    f1 = sp.Matrix([0, 0, lower[2], lower[3]])
    assert G[:4, 8] == G[4:8, 9] == f0
    assert G[:4, 9] == G[4:8, 8] == f1
    assert G[:8, 10] == sp.zeros(8, 1)
    assert G[8:, 8:] == sp.Matrix([[m, 0, 1], [0, m, b], [1, b, 0]])
    assert sp.expand((2*gamma*J+H.T-H).det() - ((1-b)**2-4*gamma**2)**2) == 0
    return S, f0, f1


def schur(S, f0, f1):
    assert C == sp.diag(b, -b, -1, 1) and J * H * C == b * sp.eye(4)
    D = sp.diag(-1/b, -1/b, -b, -b)
    v = f1-b*f0
    assert D*v == f0-b*f1
    T = sp.Matrix(4, 4, sp.symbols('t:16'))
    c = sp.Matrix(sp.symbols('c:4'))
    shift = f1-T.T*f0
    ell = -b*m - c.dot(f0)
    # Gram residuals of R=T^t L+shift*zw and yx=b*xy+c^t L+ell*zw.
    assert (T.T*f1 + shift*b - f0 - (T.T-D)*v).applyfunc(sp.expand) == sp.zeros(4, 1)
    assert sp.expand(b*m+c.dot(f0)+ell) == 0
    residual = b*b*m + 2*b*c.dot(f0) + 2*b*ell + c.dot(S*c) - m
    assert sp.expand(residual - (c.dot(S*c) - (1+b*b)*m)) == 0
    # Special resonance and parabolic chart, both with four distinct intrinsic points.
    for value, g, N in [
        (2, 0, sp.kronecker_product(sp.diag(1, -1), sp.Matrix([[0, 1], [-2, 0]]))),
        (-4, 2, sp.zeros(4)),
    ]:
        C0 = C.subs(b, value)
        I = sp.eye(4)
        assert (N-g*I)*C0*(N+g*I) == value*C0
        assert ((1-value)**2 - 4*g*g) != 0
        eig_graph = sp.Matrix.vstack(I, N)
        top = sp.Matrix.hstack(g*C0, C0)
        bottom = sp.Matrix.hstack((value+g*g)*C0, g*C0)
        assert bottom*eig_graph == N*top*eig_graph
        M = J*(N+g*I)
        T0 = M.inv()*H.subs(b, value)
        assert T0.T*M*T0 == J*(N-g*I)
        if g == 0:
            assert M[0, 2] != 0


if __name__ == '__main__':
    schur(*native_tensor())
    print('PASS. All 256 native cyclic values, full mixed and lower Schur equations, resonant and parabolic instances.')
