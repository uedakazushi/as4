"""Independent binary translations with two distinct semisimple Nakayama eigenvalues."""
from itertools import product

import sympy as sp

from verify_moduli_short_unipotent_spaces import stacked_actions, unit
from verify_moduli_torus_0011_cy_mobius import relation_matrix, v
from verify_moduli_cy_external_components import check_tangent


def simultaneous_quartics(eigenvalue):
    spectrum = [eigenvalue, -eigenvalue, eigenvalue, -eigenvalue]
    seen = set()
    blocks = {}
    for word in product(range(4), repeat=4):
        if word in seen:
            continue
        orbit = {}
        w, coef = word, 1
        while w not in orbit:
            orbit[w] = coef
            coef *= -spectrum[w[0]]
            w = w[1:]+w[:1]
        seen.update(orbit)
        if coef != 1:
            continue
        block = (sum(k in (0, 2) for k in word), sum(k >= 2 for k in word))
        blocks.setdefault(block, []).append(orbit)
    out = {}
    for block, vectors in blocks.items():
        ker = stacked_actions(vectors, [unit(2, 0), unit(3, 1)]).nullspace()
        for col in ker:
            tensor = {w: coef*a for a, vec in zip(col, vectors) if a for w, coef in vec.items()}
            out.setdefault(block, []).append(tensor)
    return out


def flatten(tensor):
    return sp.Matrix(16, 16, lambda row, col:
                     tensor.get((row//4, row%4, col//4, col%4), 0))


def verify():
    relation_words = [i for i in range(16) if i//4%2 != i%4%2]
    for root in [1, -1, sp.I, -sp.I]:
        blocks = simultaneous_quartics(root)
        for plane, endpoint, bottom in [(4, 0, 2), (0, 1, 3)]:
            if root in (1, -1):
                leading, = blocks[plane, 2]
                image = flatten(leading)[:, 5*endpoint]
                assert image[5*bottom] and sum(x != 0 for x in image) == 1
            else:
                assert [m for (j, m), forms in blocks.items() if j == plane and forms] == [3]
                form, = blocks[plane, 3]
                mat = flatten(form)
                column = mat[:, 4*endpoint+bottom]+mat[:, 4*bottom+endpoint]
                assert column[5*bottom] and sum(x != 0 for x in column) == 1
        for (j, _), tensors in blocks.items():
            if j == 2:
                for form in tensors:
                    mat = flatten(form)
                    assert mat[:, 0].is_zero_matrix and mat[:, 5].is_zero_matrix
                    assert (mat[:, 2]+mat[:, 8]).is_zero_matrix
                    assert (mat[:, 7]+mat[:, 13]).is_zero_matrix
        if root in (1, -1):
            leading, = blocks[2, 2]
            assert flatten(leading)[relation_words, relation_words].rank() == 8
    print('PASS: signed leading kernels, square contractions, and mixed rank eight.')


def quantum_family():
    p, q, c, h, k = sp.symbols('p q c h k')
    nil = sp.Matrix([[0, 1], [0, 0]])
    def un(x):
        return sp.eye(2)+x*nil
    gram = sp.eye(4)+c*sp.kronecker_product(nil, nil)
    adjacent = sp.kronecker_product(un(p), un(q))
    graph = relation_matrix(gram, adjacent)
    inverse_mark = sp.diag(un(-h), un(-k))
    relations = sp.kronecker_product(sp.eye(4), inverse_mark)*graph
    check_tangent('independent shears', relations, {p: 1, q: 2, c: 3, h: 4, k: 5, v: 2},
                  (44, 42, 12, 6, 16), field=sp.QQ)


if __name__ == '__main__':
    verify()
    quantum_family()
