#!/usr/bin/env python3
"""Exact rigid component certificate for the central extension of Type H.

The AS input is independent of the finite rank calculation:
Le Bruyn--Smith--Van den Bergh, Math. Z. 222 (1996), Theorem 3.2.6,
pp. 185--187, Type H, gives precisely this regular central extension
(alpha=0, l_1=x_1, l_2=l_3=0). Theorem 3.1.3 and Section 2 give
AS regularity, Koszulness, and Hilbert series (1-t)^(-4).
The same presentation appears in Bhatoy--Ingalls--LaRoche--Nookala,
arXiv:2511.08390v1, Table 11, p. 31; Table 3 records HH^2_0=0.

All ranks and maximal minors are computed in the exact field QQ(i).
The code reads no external certificate and writes no output files.
"""

import json

import sympy as sp

from moduli_tangent import (
    WORD_INDEX2, build_tangent_data, certificate_report, rank_minor,
    relation_matrix,
)


def relations():
    """Ordered generators x_1,x_2,x_3,z, internally numbered 0,1,2,3."""
    return relation_matrix([
        {(0, 0): 1, (1, 1): -1, (0, 3): 1},
        {(0, 1): 1, (1, 0): -1, (2, 2): sp.I},
        {(1, 2): 1, (2, 1): -sp.I},
        *[{(3, j): 1, (j, 3): -1} for j in range(3)],
    ])


def verify():
    field = sp.QQ.algebraic_field(sp.I)
    data = build_tangent_data(relations(), coefficient_domain=field)
    report = certificate_report(data)
    expected = {
        "degree3_rank_minor": (44, sp.I),
        "tangent_rank_minor": (45, -2**23 * sp.I),
        "orbit_rank_minor": (15, -2**5 * sp.I),
        "parameter_rank_minor": (0, 1),
        "saturated_family_rank_minor": (15, -2**5 * sp.I),
    }
    for key, (rank, determinant) in expected.items():
        assert report[key]["rank"] == rank
        assert field.from_sympy(sp.sympify(report[key]["determinant"])) == field.from_sympy(sp.sympify(determinant))
    assert report["tangent_dimension"] == 15

    blocks = []
    for generator in range(4):
        commutator = sp.zeros(16, 4)
        for coefficient in range(4):
            commutator[WORD_INDEX2[(coefficient, generator)], coefficient] += 1
            commutator[WORD_INDEX2[(generator, coefficient)], coefficient] -= 1
        blocks.append(data["quotient2"] * commutator)
    constraint = sp.Matrix.vstack(*blocks)
    center_minor = rank_minor(constraint, coefficient_domain=field)
    assert center_minor["rank"] == 3
    assert center_minor["determinant"] == "1"
    assert constraint[:, 3] == sp.zeros(40, 1)
    report.update({
        "status": "PASS",
        "family": "central_extension_type_H",
        "center_degree_one_constraint": center_minor,
        "center_degree_one_basis": ["z"],
        "component_dimensions": {
            "relation": 15,
            "generic_automorphism": 1,
            "rational_isomorphism_quotient": 0,
            "GL4_stack": -1,
        },
        "scope": "Exact ranks and linear center; AS regularity is the separate cited theorem.",
    })
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), ensure_ascii=False, indent=2))
