#!/usr/bin/env python3
"""Exact certificates for the ternary-curvature identity (characteristic zero).

Dependencies: Python 3 and SymPy. No numerical specialization is used in the
polynomial identities. The Hesse calculation plus the nonzero dominance minor
proves the general identity by the covariance stated in the manuscript. The
six generic-cubic minors at H=I are an independent symbolic cross-check.
"""

from itertools import combinations, combinations_with_replacement
import json

import sympy as sp


TRIPLES = list(combinations_with_replacement(range(3), 3))
PAIRS = list(combinations_with_replacement(range(3), 2))
WEDGES = [(1, 2), (2, 0), (0, 1)]


def curvature(cubic, metric_inverse):
    """Return K_(ij),(kl) = f_il^t H f_jk - f_ik^t H f_jl."""
    def f(i, j, k):
        return cubic[tuple(sorted((i, j, k)))]

    def vector(i, j):
        return sp.Matrix([f(r, i, j) for r in range(3)])

    def entry(a, b):
        i, j = WEDGES[a]
        k, l = WEDGES[b]
        return sp.expand(
            (vector(i, l).T * metric_inverse * vector(j, k)
             - vector(i, k).T * metric_inverse * vector(j, l))[0]
        )

    return sp.Matrix(3, 3, entry)


def verify_hesse_identities():
    c, d = sp.symbols("c d")
    h = sp.symbols("h0:6")
    H = sp.Matrix([[h[0], h[3], h[4]],
                   [h[3], h[1], h[5]],
                   [h[4], h[5], h[2]]])
    cubic = {
        triple: c if len(set(triple)) == 1
        else d if len(set(triple)) == 3 else sp.S.Zero
        for triple in TRIPLES
    }
    K = curvature(cubic, H)
    expected_K = sp.Matrix([
        [d**2*h[0]-c**2*h[5], c*d*h[2]-d**2*h[3], c*d*h[1]-d**2*h[4]],
        [c*d*h[2]-d**2*h[3], d**2*h[1]-c**2*h[4], c*d*h[0]-d**2*h[5]],
        [c*d*h[1]-d**2*h[4], c*d*h[0]-d**2*h[5], d**2*h[2]-c**2*h[3]],
    ])
    assert K == expected_K
    gamma = d**4 - c**3*d
    difference = K.adjugate() - gamma*H.adjugate()
    # These are exactly the three linear equations for membership in
    # span(F_0,F_1,F_2) on the dense chart c != 0.
    for i, j, r in [(1, 2, 0), (0, 2, 1), (0, 1, 2)]:
        polynomial = sp.Poly(
            sp.expand(c*difference[i, j]-d*difference[r, r]), c, d, *h
        )
        assert polynomial.is_zero
    return {"universal_polynomial_identities": 3,
            "cofactor_multiplier": "d^4-c^3*d"}


def verify_hesse_dominance():
    # The cubic has tensor values F_000=F_111=F_222=2, F_012=1.
    cubic = {
        triple: sp.Integer(2) if len(set(triple)) == 1
        else sp.Integer(1) if len(set(triple)) == 3 else sp.S.Zero
        for triple in TRIPLES
    }

    def f(indices):
        return cubic[tuple(sorted(indices))]

    columns = []
    for a in range(3):
        for b in range(3):
            # Pullback along P=I+epsilon E_ab: replace an occurrence of b by a.
            columns.append(sp.Matrix([
                sum(f(triple[:position] + (a,) + triple[position+1:])
                    for position in range(3) if triple[position] == b)
                for triple in TRIPLES
            ]))
    columns.append(sp.Matrix([
        int(len(set(triple)) == 1) for triple in TRIPLES
    ]))  # the c-direction
    jacobian = sp.Matrix.hstack(*columns)
    determinant = jacobian.det(method="domain-ge")
    assert determinant == 27648
    return {"rows": [list(triple) for triple in TRIPLES],
            "columns": "E00,E01,E02,E10,E11,E12,E20,E21,E22,d/dc",
            "point": {"c": 2, "d": 1},
            "determinant": int(determinant), "rank": 10}


def verify_generic_cubic_at_identity_metric():
    variables = sp.symbols(" ".join(
        "f" + "".join(map(str, triple)) for triple in TRIPLES
    ))
    cubic = dict(zip(TRIPLES, variables))

    def f(i, j, k):
        return cubic[tuple(sorted((i, j, k)))]

    K = curvature(cubic, sp.eye(3))
    adjugate = K.adjugate().applyfunc(sp.expand)
    matrix = sp.Matrix([
        [f(0, i, j), f(1, i, j), f(2, i, j), int(i == j), adjugate[i, j]]
        for i, j in PAIRS
    ])
    checked_rows = []
    for rows in combinations(range(6), 5):
        submatrix = matrix[list(rows), :]
        # Laplace first in the quartic last column, then in the constant
        # identity-matrix column. The remaining determinants are only 3x3.
        determinant = sp.S.Zero
        for i in range(5):
            minor = submatrix.minor_submatrix(i, 4)
            cofactor = sp.S.Zero
            for j in range(4):
                if minor[j, 3] != 0:
                    cofactor += ((-1)**(j+3)*minor[j, 3]
                                 * minor.minor_submatrix(j, 3).det(method="domain-ge"))
            determinant += (-1)**(i+4)*submatrix[i, 4]*cofactor
        assert sp.Poly(sp.expand(determinant), *variables).is_zero, rows
        checked_rows.append(list(rows))
    return {"field": "Q", "cubic_variables": len(variables),
            "metric_inverse": "I3", "zero_5_by_5_minors": checked_rows}


def main():
    report = {
        "status": "PASS",
        "hesse": verify_hesse_identities(),
        "dominance": verify_hesse_dominance(),
        "independent_generic_cubic_check": verify_generic_cubic_at_identity_metric(),
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
