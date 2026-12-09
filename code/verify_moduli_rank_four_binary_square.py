#!/usr/bin/env python3
"""Exact universal identities for singular binary contraction at rank(D)=4.

The full-coefficient normalization and the all-degree obstruction are proved
in the manuscript. This verifies the resulting rational identities over Q,
not merely samples or a truncated Hilbert sequence. Requires Python 3/SymPy.
"""
from itertools import product
import json

import sympy as s


def zero(entries):
    assert all(s.cancel(x) == 0 for x in entries)


def main():
    lam, c = s.symbols('lambda c', nonzero=True)
    A00, B, C, d, e, r, z, p = s.symbols('A00 B C d e r z p')
    P = s.Matrix([[A00, B, r], [B, C, z], [r, z, p]])
    K = s.Matrix([[-p*c, 0, c*r], [0, 0, 0], [c*r, 0, -c*A00]])
    equation = lam**2-c*(r*r-p*A00)

    def reduced(expr):
        num, den = s.fraction(s.cancel(expr))
        num = s.rem(num, equation, lam)
        den = s.rem(den, equation, lam)
        assert den != 0
        return s.cancel(num/den)

    def exact_zero(entries):
        assert all(reduced(x) == 0 for x in entries)

    # The two blocks (MS3), before imposing rank(M)=1.
    a0, b0, c0, e0, h0 = s.symbols('a0 b0 c0 e0 h0')
    M = s.Matrix([[a0, b0, 0], [b0, c0, 0], [0, 0, 0]])
    N = s.Matrix([[b0, c0, 0], [c0, e0, 0], [0, 0, 0]])
    polar = (M+P).adjugate()-M.adjugate()-P.adjugate()
    general_K = -polar+d*M.adjugate()-h0*N.adjugate()
    zero(general_K[:2, :2]+p*M[:2, :2].adjugate())
    zero(general_K[:2, 2]-M[:2, :2].adjugate()*s.Matrix([r, z]))
    g = s.Matrix([1, 0, 0])
    J = s.Matrix([[1, 0, 0], [0, 1, 0]])
    # Ordered basis: (ze0, ze1, V0, V1, V2, z^2).
    G = P[:2, :2].row_join(lam*J).row_join(g[:2, :])
    G = G.col_join((lam*J.T).row_join(K).row_join(s.zeros(3, 1)))
    G = G.col_join(g[:2, :].T.row_join(s.zeros(1, 3)).row_join(s.Matrix([[d]])))
    Gi = G.inv().applyfunc(reduced)
    exact_zero([G.det()+c*lam**4])
    exact_zero(Gi[:2, :2]-s.diag(-d, 0))
    exact_zero(Gi[:2, 5]-s.Matrix([1, 0]))
    exact_zero([Gi[5, 5]])
    exact_zero(K*P[:, 2]-lam**2*s.eye(3)[:, 2])
    exact_zero(K*P[:, 0]-lam**2*s.eye(3)[:, 0])
    # q is the last dual basis vector; its U-part is (1,0).
    q = Gi[:, 5]
    exact_zero(G*q-s.eye(6)[:, 5])

    cubic = {(0, 0, 0): 0, (0, 0, 1): 0,
             (0, 1, 1): c, (1, 1, 1): e}

    def F(a, i, j):
        return s.Integer(0) if 2 in (a, i, j) else cubic[tuple(sorted((a, i, j)))]

    def b(i, j):
        return s.Matrix([F(0, i, j), F(1, i, j), 0, 0, 0, P[i, j]])

    A = {(i, j, u, v): reduced((b(i, j).T*Gi*b(u, v))[0])
         for i, j, u, v in product(range(3), repeat=4)}
    wedge = [(1, 2), (2, 0), (0, 1)]
    KA = s.Matrix(3, 3, lambda a, z:
                  A[wedge[a][0], wedge[z][1], wedge[a][1], wedge[z][0]]
                  - A[wedge[a][0], wedge[z][0], wedge[a][1], wedge[z][1]])
    exact_zero(KA-K)
    exact_zero(Gi*b(2, 2)-p*q)
    exact_zero(Gi*b(0, 2)-r*q)
    exact_zero(Gi*b(1, 2)-z*q)

    # Coefficient matrices of the two symmetric relation tensors on
    # (v,x0,x1,x2). Entries, rather than commutative-polynomial conventions,
    # are checked so both off-diagonal ordered words are retained.
    r0 = s.zeros(4)
    r0[0, 0] = 1
    for i, j in product(range(3), repeat=2):
        r0[i+1, j+1] = (q.T*b(i, j))[0]
    r1 = s.zeros(4)
    r1[0, 0] = P[0, 1]
    for a in range(3):
        r1[0, a+1] = r1[a+1, 0] = F(a, 0, 1)
    for i, j in product(range(3), repeat=2):
        r1[i+1, j+1] = A[0, 1, i, j]
    expected_r0 = s.diag(1, 0, c, 0)
    cross = s.zeros(4)
    cross[0, 2] = cross[2, 0] = 1
    exact_zero(r0-expected_r0)
    exact_zero(r1-B*r0-c*cross)
    rho = s.symbols('rho', nonzero=True)
    linear = s.Matrix([1, 0, rho, 0])
    square = (r0+(rho/c)*(r1-B*r0)).subs(c, rho**2)
    zero(square-linear*linear.T)

    # The q-row is a linear combination of symmetric horizontal inputs:
    # c*r*q02-c*A00*q22 = lambda^2*q, including the isotropic p=0 chart.
    exact_zero(c*r*Gi*b(0, 2)-c*A00*Gi*b(2, 2)-lam**2*q)
    u2 = s.Matrix([0, 0, r/lam, z/lam, p/lam, 0])
    symmetric_basis = s.eye(6)[:, 0].row_join(s.eye(6)[:, 1]).row_join(u2)
    symmetric_basis = symmetric_basis.row_join(s.eye(6)[:, 5])
    symmetric_basis = symmetric_basis.row_join(Gi*b(0, 1)).row_join(q)
    determinant = reduced(symmetric_basis.det())
    assert determinant != 0
    print(json.dumps({
        'status': 'PASS',
        'parameters': 'lambda,c nonzero; lambda^2=c*(r^2-p*A00); B,C,d,e,z arbitrary',
        'general_curvature_blocks': True,
        'gram_determinant': '-c*lambda^4, modulo lambda^2=c*(r^2-p*A00)',
        'symmetric_basis_determinant': str(determinant),
        'horizontal_pairings_checked': len(A),
        'curvature_identity': True,
        'two_binary_symmetric_relations': True,
        'square_relation_identity': True,
        'all_degree_nonvanishing': 'proved in text, not inferred from finite computation'
    }, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
