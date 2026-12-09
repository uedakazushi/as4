"""Cyclic Ore extensions of a cyclically symmetric quantum three-space."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


def relations(q, scalar, square):
    words = sp.eye(16)

    def word(i, j):
        return words[:, 4*i+j]

    rows = []
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        rows.extend([square*word(i, i) + word(j, k) - q*word(k, j),
                     word(3, i) - scalar*word(j, 3)])
    return sp.Matrix.hstack(*rows)


if __name__ == "__main__":
    q, scalar = sp.symbols("q scalar")
    r = relations(q, scalar, 0)
    check_tangent("cyclic Ore extension of quantum three-space",
                  r, {q: 2, scalar: 3}, (44, 43, 14, 2, 16), field=sp.QQ)
