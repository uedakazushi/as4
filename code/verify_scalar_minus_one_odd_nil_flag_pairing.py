"""Coefficient identities excluding parallel u and singular J on the nilpotent flag."""
import sympy as sp

from verify_scalar_minus_one_odd_nil_flag_vertical import (
    COEFFICIENTS, INDEX, SKEW, SYMMETRIC, flag_basis, gram,
)


def native(q, r, u):
    forms = flag_basis() + [sp.zeros(4), sp.zeros(4)]
    forms[3][3, 3] = 1
    forms[3][1:3, 1:3], forms[4][1:3, 1:3] = q, r
    forms[4][:3, 3], forms[4][3, :3] = u, u.T
    basis = sp.Matrix([[form[p, v] for form in forms] for p, v in SYMMETRIC])
    schouten = basis * gram() * basis.T

    def entry(p, v, w, z):
        return schouten[INDEX[tuple(sorted((p, v)))], INDEX[tuple(sorted((w, z)))]]

    curve = sp.Matrix([[entry(p, z, v, w) - entry(p, w, v, z) for w, z in SKEW]
                       for p, v in SKEW])
    mixed = sp.zeros(5, 6)
    mixed[0, 0], mixed[1, 1], mixed[2, 2] = -2, -1, -1
    return gram().row_join(mixed).col_join(mixed.T.row_join(curve))


def eliminate(matrix, pivots):
    keep = [j for j in range(matrix.rows) if j not in pivots]
    pivot = matrix[pivots, pivots]
    remainder = matrix[keep, keep] - matrix[keep, pivots]*pivot.inv()*matrix[pivots, keep]
    return remainder.applyfunc(sp.factor), sp.factor(pivot.det())


def check():
    _, _, c, d, e, _, g, h, i, _, k, l, m, n, o = COEFFICIENTS
    A, B, C, F, G, Z = sp.symbols("A B C F G Z")
    q, r = sp.Matrix([[A, B], [B, C]]), sp.Matrix([[F, G], [G, Z]])
    U, N = m*q + n*r, n*q + o*r
    x, y = sp.eye(3)[:, 0], sp.eye(3)[:, 1]
    parallel, transverse = native(q, r, x), native(q, r, y)
    assert parallel[5:, 8:] == sp.Matrix([
        [0, 0, 0], [-l, -N[0, 1], -N[1, 1]], [i, N[0, 0], N[0, 1]],
        [-d+o, -h, -k], [-h, -U[0, 0], -U[0, 1]], [-k, -U[0, 1], -U[1, 1]]])
    assert transverse[5:, 8:] == sp.Matrix([
        [l, N[0, 1], N[1, 1]], [0, 0, 0], [-e, -i, -l],
        [-d, -h, -k], [-h, o-U[0, 0], -U[0, 1]], [-k, -U[0, 1], -U[1, 1]]])
    for matrix in (parallel, transverse):
        vertical = matrix[8:, 8:].subs({m: 0, n: 0, o: 0})
        assert vertical[[0, 1], [0, 1]].det() == -h**2
        assert vertical[[0, 2], [0, 2]].det() == -k**2

    first = {n: 0, o: 0, k: 0, l: 0, B: 0, C: 0, h: e*m*A/i, d: e**2*m*A/i**2}
    second = {m: 0, n: 0, k: 0, l: 0, F: 0, G: 0, Z: 0, e: -h*i/o, d: -h**2/o}
    for chart, determinant, s, v, w in (
        (first, A*m**2*i**2, c*i-e*g, Z, G),
        (second, -o**2*h**2, h*(c*o+g*h)/o, C, B),
    ):
        matrix = transverse.subs(chart)
        residual, det = eliminate(matrix, [3, 1, 4, 9])
        assert det == determinant
        residual, det = eliminate(residual, [0, 2])
        assert det == -4
        assert sp.cancel(residual[0, 1] - v*s/2) == 0
        assert sp.cancel(residual[0, 2] + 1 + w*s/2) == 0


if __name__ == "__main__":
    check()
    print("PASS: both vertical charts, zero pairing minors and both rank-one Schur obstructions")
