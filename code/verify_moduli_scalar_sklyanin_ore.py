#!/usr/bin/env python3
"""Exact certificate and point-set identities for scalar Sklyanin Ore AS4.

Run from the repository root after installing this file under code/.
All-parameter regularity and separation from cyclic Ore are proved in the
manuscript papers/as4-moduli.tex; finite ranks do not prove regularity.
"""

import json

import sympy as sp

from moduli_tangent import build_tangent_data, certificate_report, relation_matrix


p, q, lam = sp.symbols("p q lam", nonzero=True)


def scalar_ore_relation(first=p, second=q, scale=lam):
    relations = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        relations.append({(i, i): 1, (j, k): first, (k, j): second})
    for i in range(3):
        relations.append({(3, i): 1, (i, 3): -scale})
    return relation_matrix(relations)


def point_set_identities():
    x = sp.symbols("x0:3")
    y = sp.symbols("y0:3")
    multilinear = sp.Matrix([
        x[i] * y[i]
        + p * x[(i + 1) % 3] * y[(i + 2) % 3]
        + q * x[(i + 2) % 3] * y[(i + 1) % 3]
        for i in range(3)
    ])
    matrix = multilinear.jacobian(y)
    hesse = (1 + p**3 + q**3) * sp.prod(x) - p * q * sum(t**3 for t in x)
    assert sp.expand(matrix.det() - hesse) == 0
    scalar = multilinear.subs(dict(zip(y, x)), simultaneous=True)
    cyclic = multilinear.subs({y[i]: x[(i + 1) % 3] for i in range(3)},
                             simultaneous=True)
    assert all(sp.expand(scalar[i] - x[i]**2
                         - (p + q) * x[(i + 1) % 3] * x[(i + 2) % 3]) == 0
               for i in range(3))
    assert all(sp.expand(cyclic[i] - (1 + p) * x[i] * x[(i + 1) % 3]
                         - q * x[(i + 2) % 3]**2) == 0 for i in range(3))
    scalar_obstruction = 1 + (p + q)**3
    cyclic_obstruction = q**3 + (1 + p)**3
    assert scalar_obstruction.subs({p: 2, q: 3}) == 126
    assert cyclic_obstruction.subs({p: 2, q: 3}) == 54
    return {
        "hesse_determinant_identity": True,
        "scalar_point_obstruction_at_base_point": "126",
        "cyclic_point_obstruction_at_base_point": "54",
        "point_set_and_nonisomorphism_proofs": "paper",
    }


def main():
    identities = point_set_identities()
    relation = scalar_ore_relation()
    point = {p: 2, q: 3, lam: 5}
    data = build_tangent_data(relation.subs(point),
                              [relation.diff(v).subs(point) for v in (p, q, lam)])
    report = certificate_report(data)
    keys = ("degree3_rank_minor", "tangent_rank_minor", "orbit_rank_minor",
            "parameter_rank_minor", "saturated_family_rank_minor")
    assert tuple(report[key]["rank"] for key in keys) == (44, 43, 14, 3, 17)
    assert tuple(report[key]["determinant"] for key in keys) == (
        "14653564453125000000", "471147546743908328448/25390625",
        "477169056/25", "-1/5", "715753584/125")
    assert report["theta_orbit_zero"] and report["theta_parameters_zero"]
    assert report["tangent_dimension"] == 17
    delta = (1 + 2**3 + 3**3)**3 - 27 * 2**3 * 3**3
    assert delta == 40824
    report.update({"point": {str(k): str(v) for k, v in point.items()},
                   "ambient_component_certificate": True})
    print(json.dumps({"status": "PASS", "symbolic_identities": identities,
                      "sklyanin_hesse_discriminant": delta,
                      "certificate": report,
                      "new_ambient_components_certified": 1,
                      "generic_nonisomorphism_to_cyclic_Ore": "proved_in_paper",
                      "all_AS4_components_determined": False,
                      "formal_proof_checked": False}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
