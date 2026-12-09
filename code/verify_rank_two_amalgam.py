"""Exact coefficient checks for the shared-square amalgam and its ternary factors."""
from itertools import combinations

import sympy as sp


def projective_square_test(relations, parameters, open_factor, equations=()):
    """Exclude a square in the span of three independent symmetric relations."""
    entries = [(i, j) for i in range(3) for j in range(i, 3)]
    assert all(matrix == matrix.T for matrix in relations)
    x = sp.symbols("X:3")
    inverse = sp.Symbol("inverse")
    columns = [sp.Matrix([r[i, j] for i, j in entries]) for r in relations]
    columns.append(sp.Matrix([x[i] * x[j] for i, j in entries]))
    augmented = sp.Matrix.hstack(*columns)
    minors = [augmented[list(rows), :].det() for rows in combinations(range(6), 4)]
    # The four columns are dependent exactly when all four-row minors vanish.
    for index, coordinate in enumerate(x):
        chart = {variable: 0 for variable in x[:index]}
        chart[coordinate] = 1
        polys = [p.subs(chart) for p in minors] + list(equations)
        polys.append(inverse * open_factor - 1)
        variables = (*x[index + 1:], *parameters, inverse)
        assert list(sp.groebner(polys, *variables, domain=sp.QQ)) == [1]


def shared_coefficients():
    h, ell, m, beta, kappa = sp.symbols("h ell m beta kappa")
    constraints = sp.groebner([h * ell, h * m, ell * m + h**2 + sp.Rational(1, 16)],
                              h, ell, m, domain=sp.QQ)
    matrix = sp.Matrix([[h, m], [ell, h]])
    sigma = -4 * matrix
    for entry in list(sigma**2 + sp.eye(2)) + list((sp.eye(2) - 4*matrix)*sigma + sp.eye(2) + 4*matrix):
        assert constraints.reduce(entry.expand())[1] == 0
    for u, w, q, basis_det, square_det in [
        ((4, 0), (beta, 1), (1, 0), 4, 1),
        ((4, 4*kappa), (kappa, 1), (1, 1), 4*(1-kappa**2), 1-kappa**2),
    ]:
        assert sp.expand(sp.Matrix([u, w]).det() - basis_det) == 0
        assert sp.expand(sp.Matrix([q, [c**2 for c in w]]).det() - square_det) == 0


def ternary_factors():
    def pair(i, j):
        matrix = sp.zeros(3)
        matrix[i, j] = 1
        return matrix

    # In each case transform the original relation matrices by id tensor g^{-1}.
    bc, cb, bd, db, cd, dc = [pair(i, j) for i, j in ((0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1))]
    bb, cc, dd = [pair(i, i) for i in range(3)]
    r, s, w, v = sp.symbols("r s w v")
    relations = [bc+cb, w*(db-bd)+v*(dc-cd), dd+r*bb+s*cc]
    sign = sp.diag(1, 1, -1)
    projective_square_test([a*sign for a in relations], (r, s, w, v), r*v**2-s*w**2)

    # The ordered letters are now s_0,p,z and then x,q,p respectively.
    D, E, F = sp.symbols("D E F")
    relations = [bd-db, bc+cb-D*dd, cc-E*bb-F*dd]
    projective_square_test([a*sign for a in relations], (D, E, F), F**2+E*D**2)

    m, k = sp.symbols("m k")
    relations = [cb-m*bc, dc-cd-k*bb, dd+cc]
    inverse = sp.diag(1, m, -m)
    twisted = [(a*inverse).applyfunc(lambda p: sp.rem(p, m**2+1, m)) for a in relations]
    projective_square_test(twisted, (m, k), k, (m**2+1,))


if __name__ == "__main__":
    shared_coefficients()
    ternary_factors()
    print("PASS: both shared-square presentations and all projective square charts of three twisted factors.")
