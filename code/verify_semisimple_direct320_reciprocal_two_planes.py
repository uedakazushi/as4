"""Exact finite identities used for the reciprocal multiplicity-(2,2) atlas."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod

import sympy as sp


def check_twist_and_projectors():
    """Audit the right rotation, the second contraction and the idempotent test."""
    indices = range(4)
    sets = list(combinations(indices, 2))
    for chosen in sets:
        weight = [int(i in chosen) for i in indices]
        valid = 0
        for word in product(indices, repeat=4):
            w = [weight[i] for i in word]
            if sum(w) != 2:
                continue
            valid += 1
            # Phi = g^3 tensor g^2 tensor g tensor 1 on a quartic word.
            exponent = 3 * w[0] + 2 * w[1] + w[2]
            rotated = 3 * w[3] + 2 * w[0] + w[1]
            assert rotated - exponent == 4 * w[3] - 2
            # At fixed final two letters, the prefix action of Phi differs
            # from (1 tensor g^-1) by a scalar fixed by the contraction.
            assert exponent + w[1] == 3 * (2 - w[2] - w[3]) + w[2]
        assert valid == 96
        projector = sp.diag(*weight)
        identity = sp.eye(4)
        operator = sp.kronecker_product(projector, identity) + sp.kronecker_product(identity, projector)
        identity2 = sp.eye(16)
        spectral = [
            (operator - identity2) * (operator - 2 * identity2) / 2,
            operator * (2 * identity2 - operator),
            operator * (operator - identity2) / 2,
        ]
        for i, proj in enumerate(spectral):
            assert proj == sp.diag(*(int(weight[a] + weight[b] == i) for a, b in product(indices, repeat=2)))
        assert sum(spectral, sp.zeros(16)) == identity2
    return sets


def check_hilbert():
    x, y, m = sp.symbols('X Y m')
    numerator = 1 - 2*x - 2*y + m*(x*x + y*y) + (6 - 2*m)*x*y - 2*(x*x*y + x*y*y) + x*x*y*y
    assert sp.expand(numerator.subs(m, 1) - (1 - x)**2 * (1 - y)**2) == 0
    for relation_count, expected in [(2, [1, 2, 2, 0, -4]), (3, [1, 2, 1, -4])]:
        coefficients = [1, 2]
        while len(coefficients) < len(expected):
            coefficients.append(2*coefficients[-1] - relation_count*coefficients[-2])
        assert coefficients == expected


def check_sharp_examples(sets):
    entries = [2, 3, Fraction(1, 6), 5, Fraction(2, 5), 15]
    q = [[Fraction(1) for _ in range(4)] for _ in range(4)]
    for (i, j), value in zip(sets, entries):
        q[i][j] = Fraction(value)
        q[j][i] = 1 / q[i][j]
    assert all(prod(row) == 1 for row in q)
    assert len({q[i][j] for i in range(4) for j in range(4) if i != j}) == 12
    all_permutations = list(permutations(range(4)))
    symmetries = [p for p in all_permutations if all(q[p[i]][p[j]] == q[i][j] for i, j in product(range(4), repeat=2))]
    assert symmetries == [(0, 1, 2, 3)]
    for group, expected_orbits in [(symmetries, 6), (all_permutations, 1)]:
        representatives = {min(tuple(sorted(p[i] for i in chosen)) for p in group) for chosen in sets}
        assert len(representatives) == expected_orbits


if __name__ == '__main__':
    marks = check_twist_and_projectors()
    check_hilbert()
    check_sharp_examples(marks)
    print('PASS reciprocal two-plane twist, six marking projectors, bigraded numerator and sharp orbit counts 6/1')
