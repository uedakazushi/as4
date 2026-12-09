"""Check the cyclic tensor blocks, Schur identities, and PBW cubic counts."""

from itertools import product

import sympy as sp


J = sp.Matrix([[0, 1], [-1, 0]])
kron = sp.kronecker_product


def alternating_blocks(x, y):
    return kron(x, J) + kron(J, y), -kron(x, J) + kron(J, y)


def zero(matrix):
    assert matrix.applyfunc(sp.expand) == sp.zeros(*matrix.shape)


def symbolic_blocks():
    a, b, c, d, e, f = sp.symbols("a b c d e f")
    x = sp.Matrix([[a, b], [b, c]])
    y = sp.Matrix([[d, e], [e, f]])
    p = sp.Matrix(2, 2, sp.symbols("p:4"))
    s = sp.Matrix(2, 2, sp.symbols("s:4"))
    k, k_prime = alternating_blocks(x, y)
    t = kron(J, J)
    delta = x.det() - y.det()
    zero(k * t * k_prime * t - delta * sp.eye(4))
    for form in (k, k_prime):
        assert sp.expand(form.det() - delta**2) == 0
    cross = -kron(p.T, s)
    m, n = J * p.T, J * s
    first = delta * x + n.det() * m.T * x * m
    second = delta * y + m.det() * n.T * y * n
    zero(delta * k_prime + cross.T * t * k_prime * t * cross
         - (-kron(first, J) + kron(J, second)))

    for sign in (-1, 1):
        u, v = sp.symbols("u v", nonzero=True)
        diagonal = sp.diag(u, v)
        zero(diagonal.T * x * diagonal - sign * u * v * x
             - sp.Matrix([[u*(u-sign*v)*a, u*v*(1-sign)*b],
                          [u*v*(1-sign)*b, v*(v-sign*u)*c]]))
        jordan = sp.Matrix([[u, 1], [0, u]])
        defects = jordan.T * x * jordan - sign * u**2 * x
        dimension = len(sp.linear_eq_to_matrix(list(defects), [a, b, c])[0].nullspace())
        assert dimension == (1 if sign == 1 else 0)
        if sign == 1:
            zero(defects.subs({a: 0, b: 0}))


def native_example(p, s, x, y, sign):
    k, k_prime = alternating_blocks(x, y)
    m, n = J * p.T, J * s
    assert x.det() - y.det() == -sign * p.det() * s.det()
    zero(m.T * x * m - sign * m.det() * x)
    zero(n.T * y * n - sign * n.det() * y)
    data = {}

    def orbit(word, value):
        for _ in range(4):
            assert data.setdefault(word, value) == value
            value *= -1 if word[-1] < 2 else 1
            word = (word[-1],) + word[:-1]

    for i, j, h, ell in product(range(2), repeat=4):
        orbit((i, h, j+2, ell+2), p[i, h] * s[j, ell])
        orbit((i, j+2, h, ell+2), k[2*i+j, 2*h+ell])
    assert len(data) == 96
    mixed = [(u, v) for u in range(2) for v in range(2, 4)]
    pairs = mixed + [word[::-1] for word in mixed]
    cross = -kron(p.T, s)
    expected = k.row_join(cross).col_join((-cross.T).row_join(k_prime))
    assert sp.Matrix([[data[left+right] for right in pairs] for left in pairs]) == expected

    letters = range(4)
    flats = []
    for split in (1, 2, 3):
        left = list(product(letters, repeat=split))
        right = list(product(letters, repeat=4-split))
        flats.append(sp.Matrix([[data.get(u+v, 0) for v in right] for u in left]))
    assert [f.rank() for f in flats] == [4, 6, 4]
    relations = sp.Matrix.hstack(*flats[1].columnspace())
    ambient = list(product(letters, repeat=3))
    insertions = kron(sp.eye(4), relations).row_join(kron(relations, sp.eye(4)))
    dimensions = []
    for v_count in range(4):
        rows = [i for i, word in enumerate(ambient) if sum(a >= 2 for a in word) == v_count]
        dimensions.append(len(rows) - insertions[rows, :].rank())
    assert dimensions == [4, 6, 6, 4]


def main():
    symbolic_blocks()
    symmetric = sp.Matrix([[0, 1], [1, 0]])
    native_example(J, J, symmetric, sp.zeros(2), 1)
    native_example(symmetric, J, sp.diag(1, -1), sp.zeros(2), -1)
    jordan_relation = sp.Matrix([[-1, -1], [1, 0]])
    native_example(jordan_relation, J, sp.zeros(2), sp.eye(2), 1)
    print("PASS balanced (2,2) involutions: Schur identities, eigenforms, native signed quartics and PBW cubic dimensions")


if __name__ == "__main__":
    main()
