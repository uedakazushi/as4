"""Lift every fourth regular unipotent branch to a weight-0012 Jordan Ore family."""
from itertools import combinations_with_replacement

import sympy as sp

from verify_moduli_regular_unipotent_cy import (
    PAIRS, a, b, c, cyclic_source, d, e, f, g, h, l, pair_bases, u,
)


def commutators():
    coefficients = {g: 0, h: 0, c: -2*b, a: 0, d: 0, e: 0, f: 0}
    relations = cyclic_source().subs(coefficients) * pair_bases()[1]
    pivots = [i for i, (x, y) in enumerate(PAIRS) if x > y]
    relations = (relations * relations[pivots, :].inv()).applyfunc(sp.expand)
    def word(i, j):
        return sp.eye(16)[:, PAIRS.index((i, j))]
    commute = [word(i, j)-word(j, i) for i, j in PAIRS if i > j]
    commute[3] -= b*word(0, 0)
    commute[4] -= b*word(0, 1)-u*word(0, 0)
    commute[5] -= 2*b*word(1, 1)-3*b*word(0, 2)-u*word(0, 1)-l*word(0, 0)
    assert relations == sp.Matrix.hstack(*commute)


def centralizers():
    x, y, z = letters = sp.symbols("x y z")
    coeff = sp.symbols("a:18")
    pairs = list(combinations_with_replacement(letters, 2))
    delta = [sum(coeff[6*i+j]*a*b for j, (a, b) in enumerate(pairs)) for i in range(3)]
    def apply(operator, polynomial):
        return sum(v * polynomial.diff(t) for v, t in zip(operator, letters))
    divergence = sum(v.diff(t) for v, t in zip(delta, letters))
    basis = [b*x**2, b*x*y-u*x**2, 2*b*y**2-3*b*x*z-u*x*y-l*x**2]
    for parameter, weight in ((0, 0), (1, 0), (1, 1)):
        jordan = (0, x+parameter*y, y+2*parameter*z)
        forms = [apply(jordan, v)-apply(delta, sp.sympify(t))-weight*parameter*v for v, t in zip(delta, jordan)]
        rows = [row for form in forms+[divergence] for row in sp.Poly(form, *letters).coeffs()]
        matrix = sp.Matrix(rows).jacobian(coeff)
        assert matrix.rank() == 15
        if parameter == 0:
            vector = sp.Matrix([sp.Poly(v, *letters).coeff_monomial(i*j)
                                for v in basis for i, j in pairs])
            assert matrix*vector == sp.zeros(matrix.rows, 1)
            assert vector.jacobian([b, u, l]).rank() == 3


if __name__ == "__main__":
    commutators()
    centralizers()
    print("PASS fourth PBW row; special and general divergence-free kernels have dimension three.")
