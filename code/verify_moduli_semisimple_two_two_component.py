#!/usr/bin/env python3
"""Exact tables, sign twists, and a fixed characteristic-zero Z_22 certificate.

Requires Python and SymPy, plus the repository's code/moduli_tangent.py.
Run from any directory. The JSON certificate is read from research/moduli,
or beside this file when checking the standalone research fragment.

The AS property is supplied by the all-parameter Koszul-filtration proof in
SCALAR_MINUS_ONE_ODD_RANK_FOUR_SEMISIMPLE.tex. This code does not infer AS
regularity from finite-degree ranks. Every table equality is symbolic;
the component certificate uses one fixed rational point and fixed minors.
"""
from pathlib import Path
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
# The second location supports the separate fragment before integration.
for directory in (HERE, HERE.parent / "as4" / "code"):
    if (directory / "moduli_tangent.py").is_file():
        sys.path.insert(0, str(directory))
        break
from moduli_tangent import build_tangent_data


from sem22_relations import first_table, second_table, chart, zero


def fixed_minor(matrix, certificate):
    rows = certificate["rows_zero_based"]
    columns = certificate["columns_zero_based"]
    assert len(rows) == len(columns) == certificate["rank"]
    determinant = matrix.extract(rows, columns).det(method="domain-ge")
    assert determinant == sp.Rational(certificate["determinant"])
    assert determinant != 0
    return determinant


def main():
    s, r, lam, alpha, gamma, C = sp.symbols("s r lambda alpha gamma C")
    relation = first_table(s, r, lam, alpha, gamma, C)
    global_pivots = [1, 4, 3, 12, 2, 7]  # xy,yx,xq,qx,xp,yq
    det = sp.expand(relation.extract(global_pivots, range(6)).det())
    assert sp.expand(det + 2*lam) == -(alpha*gamma - 1 - lam**2)
    print("PASS: global rank-six minor is -2*lambda, including alpha/gamma zero")

    # Dense alpha chart suffices for equality of regular maps on the integral
    # whole source; the global minor above guarantees both maps extend.
    relation = relation.subs(gamma, (1+lam**2)/alpha)
    sign = sp.diag(1, -1, -1, 1)
    twist_operator = sp.kronecker_product(sp.eye(4), sign)
    target = first_table(s, r, -lam, -alpha, -(1+lam**2)/alpha, -C)
    assert zero(chart(twist_operator*relation, global_pivots)
                - chart(target, global_pivots))
    print("PASS: first-table sign twist, all 96 coefficients")

    dense_pivots = [1, 4, 3, 12, 2, 8]  # xy,yx,xq,qx,xp,px
    normalized = chart(relation, dense_pivots)
    A0, B0, E0, F0 = -s/alpha, r-lam*s/alpha, 1/alpha, lam/alpha
    assert zero(normalized[7, :] - sp.Matrix([[A0, B0, 0, 0, E0, F0]]))
    assert zero(normalized[13, :] - sp.Matrix([[B0, -A0, 0, 0, F0, -E0]]))

    u, v, A = sp.symbols("u v A")
    boundary = second_table(u, v, A, C)
    boundary_target = second_table(-u, -v, -A, -C)
    assert zero(chart(twist_operator*boundary, dense_pivots)
                - chart(boundary_target, dense_pivots))
    print("PASS: t=0 sign twist, all 96 coefficients, including A=0")

    filename = "semisimple_two_two_component_certificate.json"
    paths = [HERE.parent / "research" / "moduli" / filename, HERE / filename]
    certificate_path = next(path for path in paths if path.is_file())
    cert = json.loads(certificate_path.read_text())
    assert cert["source_coordinates"] == ["s", "r", "lambda", "alpha", "C"]
    coordinates = (s, r, lam, alpha, C)
    point = dict(zip(coordinates, map(sp.Rational, cert["source_point"])))
    assert point == {s: 2, r: 3, lam: 5, alpha: 2, C: 7}
    assert sp.cancel((1+lam**2)/alpha).subs(point) == sp.Rational(cert["gamma"])
    data = build_tangent_data(relation.subs(point),
                             [relation.diff(z).subs(point) for z in coordinates])
    assert ["".join(map(str, word)) for word in data["normal2_words"]] == cert["quotient2_words"]
    assert ["".join(map(str, word)) for word in data["normal3_words"]] == cert["quotient3_words"]
    assert data["theta"]*data["orbit"] == sp.zeros(80, 16)
    assert data["theta"]*data["parameters"] == sp.zeros(80, 5)
    matrices = {
        "degree3_rank_minor": data["mu"],
        "tangent_rank_minor": data["theta"],
        "orbit_rank_minor": data["orbit"],
        "parameter_rank_minor": data["parameters"],
        "saturated_family_rank_minor": data["orbit"].row_join(data["parameters"]),
    }
    assert [cert[key]["rank"] for key in matrices] == [44, 42, 15, 5, 18]
    residues = []
    for key, matrix in matrices.items():
        determinant = fixed_minor(matrix, cert[key])
        residues.append(int(determinant.p) % 65537 * pow(int(determinant.q), -1, 65537) % 65537)
    assert residues == [54416, 2793, 35892, 64146, 60921]
    # The 18 independent saturated columns lie in ker(Theta), whose dimension
    # is at most 18 by its fixed 42-minor. Thus both bounds are equalities.
    assert data["theta"].shape == (80, 60)
    assert data["orbit"]*sp.Matrix([1 if i == j else 0
                                   for i in range(4) for j in range(4)]) == sp.zeros(60, 1)
    print("PASS: fixed exact minors (mu,Theta,O,P,OP)=(44,42,15,5,18)")
    print("PASS: Theta*O=Theta*P=0; tangent and saturated-image dimension 18")


if __name__ == "__main__":
    main()
