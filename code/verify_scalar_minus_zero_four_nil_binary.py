"""Central squares and the nilpotent two-block, one-dimensional W² obstruction."""
from itertools import combinations, product

import sympy as sp

from verify_scalar_minus_four_commutators import mixed_tensor


def odd_pairings():
    nil = sp.zeros(4)
    nil[0, 2] = nil[1, 3] = 1
    top = mixed_tensor(nil)
    assert all(not value or sum(i >= 2 for i in word) == 1 for word, value in top.items())

    def odd(i, j, k, l):
        return top[i, j, k, l] - top[j, i, k, l] + top[i, j, l, k] - top[j, i, l, k]

    pairs = list(combinations(range(4), 2))
    syms = [(a, b) for a in range(4) for b in range(a, 4)]
    matrix = sp.Matrix([[odd(a, b, c, d) for c, d in syms] for a, b in pairs])
    assert matrix.rank() == 4
    row = lambda i, j: matrix[pairs.index((i, j)), :]
    col = lambda i, j: matrix[:, syms.index((i, j))]
    zero = sp.zeros(6, 1)
    assert row(2, 3) == sp.zeros(1, 10) and row(0, 3) == row(1, 2)
    assert all(col(i, j) == zero for i, j in ((2, 2), (2, 3), (3, 3), (0, 2), (1, 3)))
    assert col(0, 3) == -col(1, 2) != zero
    A, B, D = sp.symbols("A B D")
    P = sp.Matrix([[A, B], [B, D]])
    image = sp.Matrix(2, 2, lambda k, l:
        sum(P[i, j] * odd(i, 2 + j, k, l) for i, j in product(range(2), repeat=2)))
    assert image == 8 * P.adjugate()


def even_reflection():
    q, t, v = sp.symbols("q t v", nonzero=True)
    binary = sp.Matrix([[q, t], [t, v]])
    hyperbolic = sp.Matrix([[0, 1], [1, 0]])
    adjacents = sp.kronecker_product(hyperbolic, binary)
    fixed = sp.eye(4)[:, [1, 2]]
    restriction = fixed.T * adjacents * fixed
    assert restriction == t * hyperbolic
    projection = fixed * restriction.inv() * fixed.T * adjacents
    involution = 2 * projection - sp.eye(4)
    gram = adjacents * involution
    assert gram.is_symmetric() and involution**2 == sp.eye(4)
    assert sp.expand(t * (gram[0, 3] - gram[1, 2]) - 2 * binary.det()) == 0


if __name__ == "__main__":
    odd_pairings()
    even_reflection()
    print("PASS: native nilpotent odd tensor, its central and adjugate pairings, balanced fixed plane")
