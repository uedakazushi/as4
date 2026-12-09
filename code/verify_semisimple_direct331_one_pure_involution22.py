"""Exact linear classification of the pure quartics and deformed cubic dimensions."""

from itertools import combinations, product

import sympy as sp

from verify_semisimple_direct330_balanced_involution22 import J, alternating_blocks, kron


def cyclic_rows(q, sign):
    basis = [sp.eye(4).col(i).reshape(2, 2) for i in range(4)]

    def entry(d, i, j, k, ell):
        return q[i, j] * d[k, ell] + d[i, j] * q[k, ell]

    return sp.Matrix([[entry(d, i, j, k, ell) - sign * entry(d, ell, i, j, k)
                       for d in basis] for i, j, k, ell in product(range(2), repeat=4)])


def check_parameters():
    p = sp.Symbol("p")
    quantum = sp.Matrix([[0, 1], [-p, 0]])
    jordan = sp.Matrix([[-1, -1], [1, 0]])
    x2, xy, yx, y2 = [sp.eye(4).col(i) for i in range(4)]
    for sign in (-1, 1):
        equations = cyclic_rows(quantum, sign)
        unique_rows = sp.Matrix.vstack(*dict.fromkeys(sp.ImmutableMatrix(equations.row(i))
                                                      for i in range(equations.rows)))
        minors = (unique_rows[list(rows), :].det() for rows in combinations(range(unique_rows.rows), 4))
        content = sp.gcd_list(list(minors))
        if sign == -1:
            expected = (p - 1)**3 * (p + 1)
            kernels = [(1, [x2, xy + yx, y2]), (-1, [yx - xy])]
        else:
            expected = (p + 1)**2 * (p**2 + 1)
            kernels = [(-1, [x2, y2])] + [(a, [yx - a * xy]) for a in (sp.I, -sp.I)]
        assert sp.Poly(content, p).monic() == sp.Poly(expected, p).monic()
        for value, vectors in kernels:
            specialized = equations.subs(p, value)
            assert specialized.rank() == 4 - len(vectors)
            for v in vectors:
                assert specialized * v == sp.zeros(16, 1)
        assert cyclic_rows(jordan, sign).rank() == 4


def deformed_example(p, s, x, y, d, pure_u):
    k, _ = alternating_blocks(x, y)
    top = {}
    for i, j, h, ell in product(range(2), repeat=4):
        for word, scalar in [((i, h, j+2, ell+2), p[i, h] * s[j, ell]),
                             ((i, j+2, h, ell+2), k[2*i+j, 2*h+ell])]:
            for _ in range(4):
                assert top.setdefault(word, scalar) == scalar
                scalar *= -1 if word[-1] < 2 else 1
                word = (word[-1],) + word[:-1]
        q = p if pure_u else s
        shift = 0 if pure_u else 2
        pure = tuple(i + shift for i in (i, j, h, ell))
        top[pure] = q[i, j]*d[h, ell] + d[i, j]*q[h, ell]
    for word in product(range(4), repeat=4):
        right = (word[-1],) + word[:-1]
        assert top.get(right, 0) == (-1 if word[-1] < 2 else 1) * top.get(word, 0)
    for split in (1, 2, 3):
        matrix = sp.Matrix([[top.get(u+v, 0) for v in product(range(4), repeat=4-split)]
                            for u in product(range(4), repeat=split)])
        assert matrix.rank() == (6 if split == 2 else 4)
        if split == 2:
            relations = sp.Matrix.hstack(*matrix.columnspace())
    insertions = kron(relations, sp.eye(4)).row_join(kron(sp.eye(4), relations))
    assert insertions.rank() == 44


def main():
    check_parameters()
    sym = sp.Matrix([[0, 1], [1, 0]])
    nil = sp.zeros(2)
    deformed_example(J, J, sym, nil, sp.Matrix([[1, 3], [3, 2]]), True)
    deformed_example(sym, J, sp.diag(1, -1), nil, J, True)
    deformed_example(J, sym, nil, sp.eye(2), sp.diag(3, 2), False)
    for a in (sp.I, -sp.I):
        q = sp.Matrix([[0, 1], [-a, 0]])
        deformed_example(J, q, sp.diag(1, -a), nil, q.T, False)
    print("PASS one-pure (2,2) involutions: all minor gcds, closed kernels, cyclicity, flattenings and deformed cubic dimensions")


if __name__ == "__main__":
    main()
