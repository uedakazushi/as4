#!/usr/bin/env python3
"""All-coefficient checks for the t=0 external double-swap containment.

Requires SymPy and sem22_relations.py beside it.
The proof uses the cyclic-secant necessary normal form, together with an
irreducible 16-parameter coefficient space. No degree bound is used as an
AS criterion, and no numerical rank experiment establishes a global claim.
"""
import sympy as sp
from sem22_relations import second_table, chart, zero


def swap_automorphism(u, v, epsilon=1):
    matrix = sp.zeros(4)
    for j, (target, scale) in enumerate(zip(
        [3, 2, 1, 0], [1, epsilon*sp.I*u/v, -epsilon*sp.I, -u/v]
    )):
        matrix[target, j] = scale
    return matrix


def six_relations(u, v, A, C):
    beta = v/u
    d, e = (A*v-sp.I*u)/u**2, (A*v+sp.I*u)/u**2
    matrix = sp.zeros(16, 6)
    matrix[0, 0], matrix[5, 0] = 1, sp.I*beta/C
    matrix[10, 1], matrix[15, 1] = sp.I/C, -beta
    for column, sign, triples in (
        (2, 1, [(0, 1, 1), (2, 3, -1)]),
        (3, 1, [(0, 2, 1), (1, 3, -beta), (2, 3, -e)]),
        (4, -1, [(0, 1, 1), (2, 3, 1)]),
        (5, -1, [(0, 2, 1), (1, 3, beta), (2, 3, d)]),
    ):
        for i, j, value in triples:
            matrix[4*i+j, column] = value
            matrix[4*j+i, column] = sign*value
    return matrix


def main():
    u, v, A, C = sp.symbols("u v A C", nonzero=True)
    # A may be zero: nonzero=True is not used for division by A anywhere.
    A = sp.Symbol("A")
    R = second_table(u, v, A, C)
    H = swap_automorphism(u, v)
    auto = sp.kronecker_product(H, H)*R
    pivots = [1, 4, 3, 12, 2, 8]
    assert zero(auto - R*auto.extract(pivots, range(6)))
    assert zero(H**4-(u/v)**2*sp.eye(4))
    assert sp.factor(H.det()) == -(u/v)**2
    print("PASS: full-source automorphism, H^4 and determinant")

    twisted = sp.kronecker_product(sp.eye(4), H.inv())*R
    normalized = six_relations(u, v, A, C)
    fixed_rows = [0, 10, 1, 4, 2, 8]
    det = sp.factor(normalized.extract(fixed_rows, range(6)).det())
    assert det == -4*sp.I/C
    assert zero(chart(twisted, fixed_rows)-chart(normalized, fixed_rows))
    print("PASS: all 96 twist coefficients, fixed minor -4*i/C")

    # Work on the ordered-root cover, where beta=-1/(rho1*rho2) and
    # d=beta*(rho1+rho2). This is the entire discriminant-nonzero open set.
    rho1, rho2 = sp.symbols("rho1 rho2", nonzero=True)
    beta = -1/(rho1*rho2)
    d = beta*(rho1+rho2)
    delta = rho2-rho1
    root_v = beta*u
    root_A = (d*u+sp.I)/beta
    N = six_relations(u, root_v, root_A, C)
    a = [sp.Matrix([1, 0, 0, -beta*rho]) for rho in (rho1, rho2)]
    b = [sp.Matrix([0, 1, rho, 0]) for rho in (rho1, rho2)]
    for index, rho in enumerate((rho1, rho2)):
        bivector = a[index]*b[index].T-b[index]*a[index].T
        assert zero(sp.Matrix(16, 1, bivector)-N[:, 4]-rho*N[:, 5])
    change = sp.Matrix.hstack(a[0], b[0], a[1], b[1])
    assert sp.cancel(change.det()) == sp.cancel(beta*delta**2)
    transformed = sp.kronecker_product(change.inv(), change.inv())*N[:, :4]
    mixed = transformed.extract([2, 3, 6, 7], range(4)).T
    expected = sp.Matrix([
        [1/beta, 0, 0, sp.I/C],
        [1/beta, 0, 0, -sp.I/C],
        [0, 0, 0, 0],
        [0, -2*sp.I/root_v, -2*sp.I/root_v, 0],
    ])/delta**2
    assert zero(mixed-expected)
    assert zero(mixed*sp.Matrix([0, 1, -1, 0]))
    minor = sp.cancel(mixed.extract([0, 1, 3], [0, 1, 3]).det())
    assert sp.cancel(minor-4/(beta*C*root_v*delta**6)) == 0
    print("PASS: both Klein roots, complementary planes, all mixed blocks")
    print("PASS: mixed rank 3 by a fixed unit minor; kernel determinant 1")

    sign = sp.diag(1, -1, -1, 1)
    Hminus = swap_automorphism(u, v, -1)
    assert Hminus == H*sign == sign*H
    opposite_source = second_table(-u, -v, -A, -C)
    assert zero(chart(sp.kronecker_product(sp.eye(4), Hminus.inv())*R, fixed_rows)
                - chart(sp.kronecker_product(sp.eye(4), H.inv())*opposite_source, fixed_rows))
    print("PASS: the second sign branch is the first branch at (-u,-v,-A,-C)")


if __name__ == "__main__":
    main()
