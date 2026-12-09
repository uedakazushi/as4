#!/usr/bin/env python3
"""Exact next-step probe for the zero-commutator nilpotent J2+J2 layer.

The all-parameter AS input and ordinary isomorphism classification are in
research/proofs/SCALAR_MINUS_ZERO_FOUR_NIL_SECANT.tex and
research/proofs/SCALAR_MINUS_ZERO_FOUR_NIL_COMPLETE.tex.
This probe records one QQ(i) tangent calculation.  It does not certify a
new irreducible component, a containing component, or a smoothing.
It reads no external input and writes no files.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import relation_matrix, build_tangent_data


def main():
    h1, h2, g1, g2, L = sp.symbols("h1 h2 g1 g2 L")
    relation = relation_matrix([
        {(2, 2): g1, (0, 0): -h1},
        {(3, 3): g2, (1, 1): -h2},
        {(0, 2): h1, (2, 0): -h1, (1, 1): 2},
        {(1, 3): h2, (3, 1): -h2, (0, 0): 2},
        {(1, 0): 1, (0, 1): sp.I},
        {(3, 0): 2, (0, 3): -2*sp.I, (2, 1): 2*sp.I,
         (1, 2): -2, (0, 1): L},
    ])
    coordinates = h1, h2, g1, g2, L
    point = dict(zip(coordinates, (2, 3, 5, 7, 11)))
    field = sp.QQ.algebraic_field(sp.I)
    data = build_tangent_data(
        relation.subs(point), [relation.diff(z).subs(point) for z in coordinates],
        coefficient_domain=field)

    def rank(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field).rank()

    ranks = {key: rank(data[key]) for key in ("mu", "theta", "orbit", "parameters")}
    ranks["saturated"] = rank(data["orbit"].row_join(data["parameters"]))
    # Reduce complex rational expressions in the exact field before zero tests.
    assert rank(data["theta"]*data["orbit"]) == 0
    assert rank(data["theta"]*data["parameters"]) == 0
    print("QQ(i), xi=i, (h1,h2,g1,g2,L)=(2,3,5,7,11)")
    print(ranks)
    print("Tangent dimension:", 60-ranks["theta"])
    print("No component certification or full-source containment is claimed.")


if __name__ == "__main__":
    main()
