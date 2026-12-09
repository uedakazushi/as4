#!/usr/bin/env python3
"""Exact checks for the dependent-column boundary of ternary curvature.

2026-12-03.  Run with Python 3 and SymPy.  No external input is needed.
The proof is the coordinate-free identity in papers/as4-moduli.tex (curvature-independence proposition).
These checks use symbolic rational functions, not floating-point samples.
"""

from itertools import combinations_with_replacement, product

import sympy as sp


PAIRS = ((1, 2), (2, 0), (0, 1))
TRIPLES = tuple(combinations_with_replacement(range(3), 3))
SYM_PAIRS = tuple(combinations_with_replacement(range(3), 2))


def tensor(values):
    return {ijk: values[tuple(sorted(ijk))] for ijk in product(range(3), repeat=3)}


def contraction(F, i, j):
    return sp.Matrix([F[r, i, j] for r in range(3)])


def slices(F):
    return [sp.Matrix(3, 3, lambda i, j: F[r, i, j]) for r in range(3)]


def curvature(F, H):
    def entry(pair, other):
        i, j = pair
        k, l = other
        value = (contraction(F, i, l).T * H * contraction(F, j, k)
                 - contraction(F, i, k).T * H * contraction(F, j, l))[0]
        return sp.cancel(value)

    return sp.Matrix([[entry(pair, other) for other in PAIRS] for pair in PAIRS])


def assert_zero(matrix):
    assert all(sp.cancel(value) == 0 for value in matrix)


def dependent_tensor(B, scalar, binary_coefficients):
    values = {}
    for ijk in TRIPLES:
        if ijk[0] == 0:
            values[ijk] = scalar * B[ijk[1], ijk[2]]
        else:
            values[ijk] = binary_coefficients[ijk]
    return tensor(values)


def check_universal_dependency():
    b00, b01, b02, b11, b12, b22 = sp.symbols("b00 b01 b02 b11 b12 b22")
    scalar = sp.Symbol("scalar")
    a, b, c, d = sp.symbols("a b c d")
    B = sp.Matrix([[b00, b01, b02], [b01, b11, b12], [b02, b12, b22]])
    binary = {(1, 1, 1): a, (1, 1, 2): b, (1, 2, 2): c, (2, 2, 2): d}
    F = dependent_tensor(B, scalar, binary)
    K = curvature(F, B.inv())
    assert_zero(K[1:, :])
    assert_zero(K[:, 1:])
    assert_zero(slices(F)[0] - scalar * B)
    print("PASS: F_e0 = scalar B implies e0 wedge W lies in rad K (generic B).")

    beta = sp.Symbol("beta", nonzero=True)
    B_nonisotropic = sp.diag(beta, 1, 1)
    Fn = dependent_tensor(B_nonisotropic, sp.Integer(1), binary)
    assert_zero(curvature(Fn, B_nonisotropic.inv())
                - sp.diag(b*b + c*c - a*c - b*d - 1/beta, 0, 0))
    B_isotropic = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    Fi = dependent_tensor(B_isotropic, sp.Integer(1), binary)
    assert_zero(curvature(Fi, B_isotropic)
                - sp.diag(c*c - a - b*d, 0, 0))
    print("PASS: both unital normal forms and their scalar curvature formulas.")


def check_rank_one_counterexample():
    F = tensor({ijk: sp.Integer(ijk[0] == ijk[2]) for ijk in TRIPLES})
    H = sp.Matrix([[1, 0, 0], [0, 2, 1], [0, 1, 2]])
    assert H.det() == 3
    K = curvature(F, H)
    assert K == sp.diag(-1, 0, 0)
    matrices = [H.inv(), *slices(F)]
    columns = sp.Matrix([[A[i, j] for A in matrices] for i, j in SYM_PAIRS])
    assert columns.rank() == 4
    assert H.inv()[1, 2] == -sp.Rational(1, 3)
    print("PASS: rank K = 1 and four independent columns occur simultaneously.")


def check_curvature_commutator_identity():
    F = tensor(dict(zip(TRIPLES, sp.symbols("f0:10"))))
    h00, h01, h02, h11, h12, h22 = sp.symbols("h00 h01 h02 h11 h12 h22")
    H = sp.Matrix([[h00, h01, h02], [h01, h11, h12], [h02, h12, h22]])
    # B [L_x,L_y] = F_x H F_y - F_y H F_x, since L_x = H F_x.
    # Matrix entry (t,z) equals K(x wedge y, z wedge t).
    Fs = slices(F)
    for x, y in PAIRS:
        form = Fs[x] * H * Fs[y] - Fs[y] * H * Fs[x]
        for z, t in product(range(3), repeat=2):
            k_value = (contraction(F, x, t).T * H * contraction(F, y, z)
                       - contraction(F, x, z).T * H * contraction(F, y, t))[0]
            assert sp.expand(form[t, z] - k_value) == 0
    print("PASS: B([L_x,L_y]z,t) = K(x wedge y,z wedge t) in all coefficients.")


if __name__ == "__main__":
    check_universal_dependency()
    check_rank_one_counterexample()
    check_curvature_commutator_identity()
    print("All ternary-curvature boundary checks passed over exact symbolic Q.")
