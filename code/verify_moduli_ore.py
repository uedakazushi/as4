#!/usr/bin/env python3
"""Exact component certificate and CY-terminal twist map for differential Ore algebras.

A = QQ[a,b,c][u; delta], with three arbitrary homogeneous quadratics delta(a,b,c).
All-parameter AS regularity uses the Ore-extension theorem (Liu--Wang--Wu,
Theorem 3.3 and Lemma 1.3); rank(mu)=44 alone is not a regularity test.
The 18-parameter family is exactly the shear-twist image of the divergence-zero
15-parameter family. This does not classify its full relative automorphism scheme.
"""

import json
from itertools import combinations_with_replacement

import sympy as sp

from moduli_tangent import (
    WORDS2, WORD_INDEX2, build_tangent_data, certificate_report, relation_matrix,
)


X = sp.symbols("a b c")
BASE_WORDS = tuple(combinations_with_replacement(range(3), 2))
MONOMIALS = tuple(X[i] * X[j] for i, j in BASE_WORDS)
NORMAL_WORDS = tuple(combinations_with_replacement(range(4), 2))


def coefficient_matrix(values):
    return sp.Matrix([
        [sp.Poly(sp.expand(value), *X).coeff_monomial(m) for m in MONOMIALS]
        for value in values
    ])


def ore_relations(coefficients):
    relations = [
        {(0, 1): 1, (1, 0): -1},
        {(0, 2): 1, (2, 0): -1},
        {(1, 2): 1, (2, 1): -1},
    ]
    for i in range(3):
        relation = {(3, i): 1, (i, 3): -1}
        for j, word in enumerate(BASE_WORDS):
            relation[word] = -coefficients[i, j]
        relations.append(relation)
    return relation_matrix(relations)


def normal2(coefficients):
    """Symbolic degree-two PBW projection; no coefficient specialization."""
    positions = {word: i for i, word in enumerate(NORMAL_WORDS)}
    normal = sp.zeros(10, 16)
    for word in WORDS2:
        i, j = word
        column = WORD_INDEX2[word]
        if i == 3 and j < 3:
            normal[positions[(j, 3)], column] = 1
            for k, base_word in enumerate(BASE_WORDS):
                normal[positions[base_word], column] += coefficients[j, k]
        else:
            normal[positions[tuple(sorted(word))], column] = 1
    return normal


def is_zero(matrix):
    return all(sp.expand(entry) == 0 for entry in matrix)


def verify_terminal_twist():
    coefficients = sp.Matrix(3, 6, sp.symbols("p0:18"))
    values = coefficients * sp.Matrix(MONOMIALS)
    divergence = sp.expand(sum(sp.diff(values[i], X[i]) for i in range(3)))
    linear = divergence / 4
    zero_values = [sp.expand(values[i] - X[i] * linear) for i in range(3)]
    assert sp.expand(sum(sp.diff(zero_values[i], X[i]) for i in range(3))) == 0
    zero_coefficients = coefficient_matrix(zero_values)
    zero_relation = ore_relations(zero_coefficients)
    relation = ore_relations(coefficients)
    h = sp.eye(4)
    for i in range(3):
        h[i, 3] = -sp.expand(linear).coeff(X[i])
    h_inverse = 2 * sp.eye(4) - h
    assert h * h_inverse == sp.eye(4) and h.det() == 1
    assert is_zero(normal2(zero_coefficients) * zero_relation)
    assert is_zero(normal2(coefficients) * relation)
    assert is_zero(
        normal2(zero_coefficients) * sp.kronecker_product(h, h) * zero_relation
    )
    twisted = sp.kronecker_product(sp.eye(4), h_inverse) * zero_relation
    assert is_zero(normal2(coefficients) * twisted)
    # Both relation matrices have their fixed, independent six leading words.
    leading_words = [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)]
    leading_rows = [WORD_INDEX2[word] for word in leading_words]
    assert relation[leading_rows, :].det() == -1
    assert twisted[leading_rows, :].det() == -1
    divergence_matrix = sp.Matrix([
        [sp.diff(sp.expand(divergence).coeff(x), coefficient)
         for coefficient in coefficients]
        for x in X
    ])
    assert divergence_matrix.rank() == 3
    return {
        "all_18_coefficients_symbolic": True,
        "divergence_map_rank": 3,
        "divergence_zero_dimension": 15,
        "delta0_formula": "delta - (div(delta)/4) * Euler",
        "H_on_u": "u - div(delta)/4",
        "H_fixes_a_b_c": True,
        "H_preserves_terminal_relations": True,
        "right_twist_relation_identity": True,
        "scope": "Shear subgroup only; full relative automorphism branches remain.",
    }


def main():
    linear = X[0] + 2 * X[1] + 3 * X[2]
    values = [X[1]**2 + X[0]*linear,
              X[2]**2 + X[1]*linear,
              X[0]**2 + X[2]*linear]
    coefficients = coefficient_matrix(values)
    derivatives = []
    for i in range(3):
        for word in BASE_WORDS:
            derivative = sp.zeros(16, 6)
            derivative[WORD_INDEX2[word], 3 + i] = -1
            derivatives.append(derivative)
    report = certificate_report(build_tangent_data(ore_relations(coefficients), derivatives))
    expected = {
        "degree3_rank_minor": (44, "-18"),
        "tangent_rank_minor": (39, "-881413062656/81"),
        "orbit_rank_minor": (12, "1944"),
        "parameter_rank_minor": (18, "-1"),
        "saturated_family_rank_minor": (21, "-1728"),
    }
    for name, (rank, determinant) in expected.items():
        assert report[name]["rank"] == rank
        assert sp.Rational(report[name]["determinant"]) == sp.Rational(determinant)
    report.update({
        "status": "PASS",
        "family": "differential_ore_over_commutative_three_space",
        "point_quadratics": [str(sp.expand(value)) for value in values],
        "coefficient_order": ["aa", "ab", "ac", "bb", "bc", "cc"],
        "point_coefficients": [[str(coefficients[i, j]) for j in range(6)] for i in range(3)],
        "terminal_twist": verify_terminal_twist(),
        "component_dimensions": {
            "relation": 21, "generic_automorphism": 4,
            "rational_isomorphism_quotient": 9, "GL4_stack": 5,
        },
        "interpretation": "Apply the manuscript's smooth-source component criterion.",
    })
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
