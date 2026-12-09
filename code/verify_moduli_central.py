#!/usr/bin/env python3
"""Exact central-extension component and global coefficient normalization.

The all-parameter AS theorem is a separate input: Iyudu--Shkarin Theorem 1.1,
Corollary 6.1 for the three-dimensional quotient, and Le Bruyn--Smith--Van den
Bergh Theorem 3.1.3 for arbitrary symmetric L and t. Low-degree ranks alone do
not replace these theorems. No external files or certificates are read/written.
"""

import json
from itertools import product

import sympy as sp

from moduli_tangent import (
    WORDS2, WORD_INDEX2, build_tangent_data, certificate_report,
    rank_minor, relation_matrix,
)


CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
VARIABLES = sp.symbols("p q l00 l01 l02 l11 l12 l22 t0 t1 t2")


def relations(p, q, linear, constants):
    result = [{(i, 3): 1, (3, i): -1} for i in range(3)]
    for i, j, k in CYCLIC:
        relation = {(i, i): 1, (j, k): p, (k, j): q, (3, 3): constants[i]}
        for r in range(3):
            relation[(r, 3)] = linear[i, r]
        result.append(relation)
    return relation_matrix(result)


def symmetric_coefficients():
    v = VARIABLES
    return sp.Matrix([[v[2], v[3], v[4]],
                      [v[3], v[5], v[6]],
                      [v[4], v[6], v[7]]]), sp.Matrix(v[8:])


def central_projection():
    """Move z to the right, modulo exactly the three central commutators."""
    projection = sp.zeros(16, 16)
    for word in WORDS2:
        changed = (word[1], 3) if word[0] == 3 and word[1] < 3 else word
        projection[WORD_INDEX2[changed], WORD_INDEX2[word]] = 1
    assert projection.rank() == 13
    return projection


def assert_zero(matrix):
    assert all(sp.expand(entry) == 0 for entry in matrix)


def verify_normalization():
    p, q = VARIABLES[:2]
    linear, constants = symmetric_coefficients()
    shifts = sp.symbols("s0:3")
    new_linear = sp.Matrix(linear)
    new_constants = sp.Matrix(constants)
    for i, j, k in CYCLIC:
        new_linear[i, i] += 2 * shifts[i]
        new_linear[i, j] += (p + q) * shifts[k]
        new_linear[i, k] += (p + q) * shifts[j]
        new_constants[i] += (shifts[i]**2 + (p+q)*shifts[j]*shifts[k]
                             + sum(linear[i, r]*shifts[r] for r in range(3)))
    assert new_linear == new_linear.T
    change = sp.eye(4)
    for i in range(3):
        change[3, i] = shifts[i]
    assert change.det() == 1
    old_relation = relations(p, q, linear, constants)
    new_relation = relations(p, q, new_linear, new_constants)
    projection = central_projection()
    assert_zero(projection * (
        sp.kronecker_product(change, change) * old_relation - new_relation
    ))
    specialized = new_linear.subs({shifts[i]: -linear[i, i]/2 for i in range(3)})
    assert all(sp.expand(specialized[i, i]) == 0 for i in range(3))
    scale = sp.symbols("scale", nonzero=True)
    scaling = sp.diag(1, 1, 1, scale)
    scaled = relations(p, q, scale*linear, scale**2*constants)
    # The central-commutator columns are multiplied by scale.
    column_scaling = sp.diag(scale, scale, scale, 1, 1, 1)
    assert_zero(projection * (
        sp.kronecker_product(scaling, scaling) * old_relation - scaled*column_scaling
    ))
    return {
        "all_11_parameters_symbolic": True,
        "translation_identity": True,
        "diagonal_L_eliminated_without_open_condition": True,
        "central_scaling_weights": {"off_diagonal_L": 1, "t": 2},
        "nonzero_slices": 6,
        "dimension_per_nonzero_slice": 7,
        "zero_slice_dimension": 2,
        "full_ordinary_twist_image_upper_bound": 22,
        "scope": "Displayed Hesse-type family only; not every degenerate cubic central extension.",
    }


def base_degree_four(p, q):
    words = tuple(product(range(3), repeat=4))
    indices = {word: i for i, word in enumerate(words)}
    base = [{(i, i): 1, (j, k): p, (k, j): q} for i, j, k in CYCLIC]
    columns = []
    for prefix_length in range(3):
        for prefix in product(range(3), repeat=prefix_length):
            for relation in base:
                for suffix in product(range(3), repeat=2-prefix_length):
                    column = sp.zeros(81, 1)
                    for word, coefficient in relation.items():
                        column[indices[prefix+word+suffix]] += coefficient
                    columns.append(column)
    matrix = sp.Matrix.hstack(*columns)
    assert matrix.shape == (81, 81)
    report = rank_minor(matrix)
    assert report["rank"] == 66
    return report


def main():
    p, q = VARIABLES[:2]
    linear, constants = symmetric_coefficients()
    relation = relations(p, q, linear, constants)
    values = [2, 3, 1, 2, 3, 5, 7, 11, 13, 17, 19]
    point = dict(zip(VARIABLES, values))
    discriminant = (1+p**3+q**3)**3 - 27*p**3*q**3
    assert (p*q*discriminant).subs(point) != 0
    derivatives = [relation.diff(variable).subs(point) for variable in VARIABLES]
    report = certificate_report(build_tangent_data(relation.subs(point), derivatives))
    expected = {
        "degree3_rank_minor": (44, "-640224"),
        "tangent_rank_minor": (38, "12967610558043834000/169"),
        "orbit_rank_minor": (15, "-38201625"),
        "parameter_rank_minor": (11, "1"),
        "saturated_family_rank_minor": (22, "5457375/2"),
    }
    for name, (rank, determinant) in expected.items():
        assert report[name]["rank"] == rank
        assert sp.Rational(report[name]["determinant"]) == sp.Rational(determinant)
    report.update({
        "status": "PASS",
        "family": "symmetric_central_extension_of_three_dimensional_sklyanin",
        "point": dict(zip(map(str, VARIABLES), values)),
        "base_discriminant": str(discriminant.subs(point)),
        "base_degree_four": base_degree_four(2, 3),
        "normalization": verify_normalization(),
        "component_dimensions": {
            "relation": 22, "generic_automorphism": 1,
            "rational_isomorphism_quotient": 7, "GL4_stack": 6,
        },
    })
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
