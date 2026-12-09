"""Exact component certificate for ordinary graded Clifford algebras.

Run: python3 code/verify_moduli_clifford.py
Dependency: SymPy; common matrix construction: code/moduli_tangent.py.
This script writes no files and overwrites no previous certificates.

The family consists of six symmetric relations
  r_ij = x_i*x_j + x_j*x_i + sum_l a_ijl*x_l**2, i<j,
with 24 independent coefficients.  It is an affine Grassmann chart in
Gr(6,Sym^2(k^4)).  Its quadratic dual is the commutative algebra with
  q_l = z_l**2 - sum_{i<j} a_ijl*z_i*z_j.

At the chosen rational point, indices are modulo four and
  q_l = z_l**2 - c_l*z_(l+1)*z_(l+2), c=(2,3,5,7).
If a common zero has one nonzero coordinate, the equations force every
coordinate nonzero.  Multiplying them then forces product(c)=1, contrary
to 210!=1.  Thus the associated quadric system is base-point free.  The
ordinary Clifford regularity theorem (Cassidy--Vancliff, Theorem 1.1)
applies; the code additionally verifies the entire degree-five quotient is
zero by a commutative 56-by-80 matrix of rank 56.

At this point the degree-three determinantal tangent has dimension 24,
the orbit tangent has dimension 15, and the 24 parameter derivatives span
the whole tangent space.  These finite rank statements, combined with the
separately proved regularity on the resultant open set, certify the
24-dimensional symmetric-relation Grassmannian as a component.  This is
not a finite AS-regularity criterion for arbitrary quadratic algebras and
does not classify all moduli components or claim novelty/formal proof.
"""

from itertools import combinations, combinations_with_replacement
import json

import sympy as sp

from moduli_tangent import build_tangent_data, certificate_report, rank_minor, relation_matrix


PAIRS = tuple(combinations(range(4), 2))
CYCLE_COEFFICIENTS = (2, 3, 5, 7)


def coefficient_matrix():
    """Rows: pairs 12,13,14,23,24,34; columns: square coefficients 1,2,3,4."""
    matrix = sp.zeros(6, 4)
    for ell, coefficient in enumerate(CYCLE_COEFFICIENTS):
        pair = tuple(sorted(((ell + 1) % 4, (ell + 2) % 4)))
        matrix[PAIRS.index(pair), ell] = coefficient
    return matrix


def commutative_degree_five_matrix(coefficients):
    """Columns: q_l times cubic monomial, in (l, lexicographic word) order."""
    cubics = tuple(combinations_with_replacement(range(4), 3))
    quintics = tuple(combinations_with_replacement(range(4), 5))
    quintic_index = {word: row for row, word in enumerate(quintics)}
    matrix = sp.zeros(56, 80)
    for ell in range(4):
        for j, word in enumerate(cubics):
            column = 20 * ell + j
            matrix[quintic_index[tuple(sorted(word + (ell, ell)))], column] += 1
            for index, pair in enumerate(PAIRS):
                matrix[quintic_index[tuple(sorted(word + pair))], column] -= coefficients[index, ell]
    return matrix


def main():
    coefficients = coefficient_matrix()
    assert all(coefficient != 0 for coefficient in CYCLE_COEFFICIENTS)
    assert sp.prod(CYCLE_COEFFICIENTS) == 210
    assert sp.prod(CYCLE_COEFFICIENTS) != 1
    relations = []
    for j, pair in enumerate(PAIRS):
        polynomial = {pair: sp.Integer(1), pair[::-1]: sp.Integer(1)}
        polynomial.update({(ell, ell): coefficients[j, ell]
                           for ell in range(4) if coefficients[j, ell]})
        relations.append(polynomial)
    relation = relation_matrix(relations)

    # Directly check the factor 1/2 in symmetric tensor representatives of
    # the commutative dual quadrics, before passing to commutative notation.
    dual_quadrics = sp.zeros(16, 4)
    for ell in range(4):
        dual_quadrics[5 * ell, ell] = 1
        for j, (a, b) in enumerate(PAIRS):
            dual_quadrics[4 * a + b, ell] = -coefficients[j, ell] / 2
            dual_quadrics[4 * b + a, ell] = -coefficients[j, ell] / 2
    assert relation.T * dual_quadrics == sp.zeros(6, 4)

    derivatives = []
    for j in range(6):
        for ell in range(4):
            derivative = sp.zeros(16, 6)
            derivative[5 * ell, j] = 1
            derivatives.append(derivative)
    data = build_tangent_data(relation, derivatives)
    report = certificate_report(data)
    quintic_minor = rank_minor(commutative_degree_five_matrix(coefficients))
    assert quintic_minor["rank"] == 56
    assert report["degree3_rank_minor"]["rank"] == 44
    assert report["tangent_rank_minor"]["rank"] == 36
    assert report["tangent_dimension"] == 24
    assert report["orbit_rank_minor"]["rank"] == 15
    assert report["parameter_rank_minor"]["rank"] == 24
    assert report["saturated_family_rank_minor"]["rank"] == 24
    report.update({
        "family": "ordinary graded Clifford, symmetric-relation Grassmann chart",
        "relation_order": ["".join(str(i + 1) for i in pair) for pair in PAIRS],
        "square_coefficient_rows": [[int(entry) for entry in coefficients.row(j)] for j in range(6)],
        "parameter_derivative_order": "a_ijl: lexicographic pair (i,j), then ell",
        "cycle_coefficients": list(CYCLE_COEFFICIENTS),
        "cycle_product": int(sp.prod(CYCLE_COEFFICIENTS)),
        "dual_degree5_map_shape": [56, 80],
        "dual_degree5_rank_minor": quintic_minor,
        "dual_degree5_quotient_dimension": 0,
        "scope": "Exact finite point certificate; regularity uses the separate base-point-free theorem",
        "status": "PASS",
    })
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
