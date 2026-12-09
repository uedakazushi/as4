#!/usr/bin/env python3
"""All-coefficient b-branch recognition and a fixed 16-dimensional certificate.

Requires SymPy, moduli_tangent.py, and the two semisimple-two-two checkers
for the shared eta tables and boundary c-automorphism. Fixed minor data are
read from research/moduli or beside this standalone fragment.
"""
from pathlib import Path
import json

import sympy as sp
from sem22_relations import second_table, chart, zero
from verify_moduli_semisimple_two_two_boundary_swap import swap_automorphism
from moduli_tangent import build_tangent_data, _field_det, _field_zero


def other_swap(C, epsilon=1):
    matrix = sp.zeros(4)
    for j, (target, scale) in enumerate(zip(
        [2, 3, 0, 1], [1, epsilon*sp.I*C, -epsilon*sp.I*C, -1]
    )):
        matrix[target, j] = scale
    return matrix


def boundary_relations(parameter):
    a = sp.sympify(parameter)
    matrix = sp.zeros(16, 6)
    # xy-i*yx, pq-i*qp, x^2-a*q^2, p^2-a*y^2,
    # [x,q]+i*y^2, [y,p]-i*q^2.
    entries = [
        [(1, 1), (4, -sp.I)],
        [(11, 1), (14, -sp.I)],
        [(0, 1), (15, -a)],
        [(10, 1), (5, -a)],
        [(3, 1), (12, -1), (5, sp.I)],
        [(6, 1), (9, -1), (15, -sp.I)],
    ]
    for column, terms in enumerate(entries):
        for row, value in terms:
            matrix[row, column] = value
    return matrix


def residue(expression):
    """Exact Q(i) reduction at i -> 256 modulo 65537."""
    real, imaginary = sp.expand(expression).as_real_imag()
    real, imaginary = sp.Rational(real), sp.Rational(imaginary)
    def rat(q):
        return int(q.p) % 65537 * pow(int(q.q), -1, 65537) % 65537
    return (rat(real)+256*rat(imaginary)) % 65537


def main():
    u, v, C = sp.symbols("u v C", nonzero=True)
    R0 = second_table(u, v, 0, C)
    Hb = other_swap(C)
    Hc = swap_automorphism(u, v)
    source_pivots = [1, 4, 3, 12, 2, 8]
    auto = sp.kronecker_product(Hb, Hb)*R0
    assert zero(auto-R0*auto.extract(source_pivots, range(6)))
    assert Hb**2 == -sp.I*C*sp.eye(4)
    assert Hb**4 == -C**2*sp.eye(4)
    assert Hb.det() == -C**2
    assert zero(Hc*Hb*Hc.inv()-sp.I*other_swap(C, -1))
    print("PASS: full A=0 b-automorphisms; H^2, H^4, determinant; signs conjugate")

    # Original u=v=... table convention is carried through the right twist.
    fixed_rows = [1, 11, 0, 10, 3, 6]
    a = sp.symbols("a")
    normalized = boundary_relations(a)
    assert normalized.extract(fixed_rows, range(6)) == sp.eye(6)
    at_normal_source = sp.kronecker_product(sp.eye(4), other_swap(1).inv())*second_table(1, a, 0, 1)
    assert zero(chart(at_normal_source, fixed_rows)-normalized)

    # Normalize every u,v,C: put C=h^2 and D in the source-preserving torus.
    h = sp.symbols("h", nonzero=True)
    D = sp.diag(1/(u*h), 1, 1/u, 1/h)
    assert zero(D*other_swap(h**2)*D.inv()-h*other_swap(1))
    original = sp.kronecker_product(sp.eye(4), other_swap(h**2).inv())*second_table(u, v, 0, h**2)
    moved = sp.kronecker_product(D, D)*original
    assert zero(chart(moved, fixed_rows)-boundary_relations(u*v))
    print("PASS: all 96 normalized relation coefficients; all parameters reduce to a=u*v")

    flip = sp.zeros(16)
    for i in range(4):
        for j in range(4):
            flip[4*i+j, 4*j+i] = 1
    symmetric = (normalized+flip*normalized)/2
    alternating = (normalized-flip*normalized)/2
    assert symmetric.rank() == 6
    assert alternating.rank() == 4
    print("PASS: pure alternating dimension 0; pure symmetric dimension 2")

    filename = "semisimple_two_two_boundary_component_certificate.json"
    here = Path(__file__).resolve().parent
    paths = [here.parent/"research"/"moduli"/filename, here/filename]
    cert = json.loads(next(p for p in paths if p.is_file()).read_text())
    assert cert["source_coordinate"] == "a"
    assert cert["source_point"] == "6"
    field = sp.QQ.algebraic_field(sp.I)
    data = build_tangent_data(normalized.subs(a, 6), [normalized.diff(a)], coefficient_domain=field)
    assert ["".join(map(str, word)) for word in data["normal2_words"]] == cert["quotient2_words"]
    assert ["".join(map(str, word)) for word in data["normal3_words"]] == cert["quotient3_words"]
    assert _field_zero(data["theta"]*data["orbit"], field)
    assert _field_zero(data["theta"]*data["parameters"], field)
    matrices = {
        "degree3_rank_minor": data["mu"],
        "tangent_rank_minor": data["theta"],
        "orbit_rank_minor": data["orbit"],
        "parameter_rank_minor": data["parameters"],
        "saturated_family_rank_minor": data["orbit"].row_join(data["parameters"]),
    }
    assert [cert[key]["rank"] for key in matrices] == [44, 44, 15, 1, 16]
    residues = []
    for key, matrix in matrices.items():
        fixed = cert[key]
        rows, columns = fixed["rows_zero_based"], fixed["columns_zero_based"]
        assert len(rows) == len(columns) == fixed["rank"]
        determinant = _field_det(matrix.extract(rows, columns), field)
        assert field.from_sympy(determinant-sp.sympify(fixed["determinant"], locals={"I":sp.I})) == field.zero
        assert determinant != 0
        residues.append(residue(determinant))
    assert residues == cert["minor_residues_65537_i_256"]
    print("PASS: fixed exact (mu,Theta,O,P,OP) minors of sizes (44,44,15,1,16)")
    print("PASS: tangent and saturated-image dimension 16; residues", residues)


if __name__ == "__main__":
    main()
