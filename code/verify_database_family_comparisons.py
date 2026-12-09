"""Check the sign-graph counts and the six-relation degeneration in the literature comparison."""

from itertools import combinations, permutations, product

import sympy as sp


def check_sign_graphs():
    vertices = range(4)
    edges = tuple(combinations(vertices, 2))
    representatives = {0: set(), 2: set(), 4: set()}
    for signs in product((-1, 1), repeat=len(edges)):
        matrix = dict(zip(edges, signs))
        products = [
            matrix[i, j] * matrix[j, k] * matrix[i, k]
            for i, j, k in combinations(vertices, 3)
        ]
        orbit = [
            tuple(matrix[tuple(sorted((p[i], p[j])))] for i, j in edges)
            for p in permutations(vertices)
        ]
        representatives[products.count(-1)].add(min(orbit))
    assert [len(classes) for classes in representatives.values()] == [3, 5, 3]
    print("All 64 labelled sign matrices: 3, 5, 3 graded-isomorphism classes.")


def check_pym_relations():
    p0, p1, s = sp.symbols("p0 p1 s", nonzero=True)
    f00, f01, f11 = sp.symbols("f00 f01 f11")
    words = tuple(product(range(4), repeat=2))
    pairs = tuple(combinations(range(4), 2))
    # x_j x_i = coefficient * x_i x_j, with the quadratic tail in row (2, 3).
    coefficients = (1, 1 / p0, p0, p1, 1 / p1, p1 / p0)
    relations = sp.zeros(len(pairs), len(words))
    for row, ((i, j), coefficient) in enumerate(zip(pairs, coefficients)):
        relations[row, words.index((j, i))] = 1
        relations[row, words.index((i, j))] = -coefficient
    tail = sp.zeros(*relations.shape)
    for word, coefficient in [((0, 0), f00), ((0, 1), f01), ((1, 1), f11)]:
        tail[5, words.index(word)] = -coefficient

    column_scaling = sp.diag(*(s ** (-word.count(3)) for word in words))
    row_scaling = sp.diag(*(s ** pair.count(3) for pair in pairs))
    transformed = row_scaling * (relations + tail) * column_scaling
    assert (transformed - relations - s * tail).applyfunc(sp.cancel).is_zero_matrix
    pivots = [words.index((j, i)) for i, j in pairs]
    assert (relations + s * tail)[:, pivots] == sp.eye(6)
    q_limit = (1, p0, 1 / p0, 1 / p1, p1, p0 / p1)
    assert all(sp.cancel(a * b - 1) == 0 for a, b in zip(coefficients, q_limit))
    print("Pym (5): all six rows scale to F -> sF, constant pivot minor 1, six limit parameters checked.")


if __name__ == "__main__":
    check_sign_graphs()
    check_pym_relations()
