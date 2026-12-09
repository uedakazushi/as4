#!/usr/bin/env python3
"""Symbolic geometry of the semisimple zero-horizontal-block family.

2026-12-03.  Independent of the tangent certificate and of the AS theorem.
Run with Python 3 and SymPy; all checks use exact polynomial arithmetic.
"""

from itertools import combinations_with_replacement, product

import sympy as sp


TRIPLES = tuple(combinations_with_replacement(range(3), 3))
WORDS2 = tuple(product(range(4), repeat=2))
WORDS4 = tuple(product(range(4), repeat=4))


def check_zero_horizontal_family():
    lam = sp.Symbol("lambda", nonzero=True)
    g = sp.symbols("g0:3")
    F = dict(zip(TRIPLES, sp.symbols("f0:10")))

    def cubic(i, j, k):
        return F[tuple(sorted((i, j, k)))] + lam * sp.LeviCivita(i, j, k)

    def phi(word):
        count = word.count(0)
        if count == 1:
            place = word.index(0)
            rotated = word[place:] + word[:place]
            return cubic(*(letter - 1 for letter in rotated[1:]))
        if count == 3:
            return g[next(letter for letter in word if letter) - 1]
        return sp.Integer(0)

    R = sp.zeros(16, 6)
    for i in range(3):
        R[i + 1, i] = R[4*(i + 1), i] = 1
        R[0, i + 3] = g[i]
        for j, k in product(range(3), repeat=2):
            R[4*(j + 1) + k + 1, i + 3] = cubic(i, j, k)

    # A single fixed projection detects the six independent columns for every F,g.
    projection = sp.zeros(6, 16)
    for i in range(3):
        projection[i, i + 1] = 1
    for i, (j, k) in enumerate(((2, 3), (3, 1), (1, 2))):
        projection[i + 3, 4*j + k] = sp.Rational(1, 2)
        projection[i + 3, 4*k + j] = -sp.Rational(1, 2)
    assert sp.simplify(projection * R) == sp.diag(1, 1, 1, lam, lam, lam)
    print("PASS: relation rank 6 globally on lambda != 0 (fixed projection).")

    top = sp.Matrix(16, 16, lambda i, j: phi(WORDS2[i] + WORDS2[j]))
    gram = sp.BlockMatrix([[sp.zeros(3), sp.eye(3)],
                           [sp.eye(3), sp.zeros(3)]]).as_explicit()
    assert all(sp.expand(entry) == 0 for entry in top - R * gram * R.T)
    assert all(phi(word) == phi(word[-1:] + word[:-1]) for word in WORDS4)
    print("PASS: cyclic top and flattening = R [[0,I],[I,0]] R^T in all coefficients.")

    N = sp.Matrix(4, 4, lambda a, b: sp.expand(sum(
        sp.LeviCivita(a, i, j, k) * phi((b, i, j, k))
        for i, j, k in product(range(4), repeat=3)) / 6))
    assert N == sp.diag(lam, -lam/3, -lam/3, -lam/3)
    recovered = sp.cancel(sp.Rational(3, 2) * sp.trace(N**3) / sp.trace(N**2))
    assert recovered == lam
    assert (3*N + recovered*sp.eye(4))/(4*recovered) == sp.diag(1, 0, 0, 0)
    print("PASS: intrinsic ordered splitting and rational eigenvalue/projector recovery.")

    seed = {lam: 1, **dict(zip(g, (1, 2, 3)))}
    seed.update({F[t]: 2 if t[0] == t[2] else 1 if len(set(t)) == 3 else 0
                 for t in TRIPLES})
    S = sp.Matrix([[sp.cancel((R[4*i+j, c] + R[4*j+i, c])/2)
                    for c in range(6)]
                   for i, j in combinations_with_replacement(range(4), 2)])
    sym_pairs = tuple(combinations_with_replacement(range(4), 2))
    rows = [sym_pairs.index(pair) for pair in ((0, 1), (0, 2), (0, 3),
                                               (1, 1), (2, 2), (3, 3))]
    assert S.subs(seed).extract(rows, range(6)).det() == 8
    print("PASS: seed symmetric projection has rank 6, with determinant 8.")


def check_nil_flag_separation():
    A, C, Z, lam, mu, f, g, j = sp.symbols("A C Z lambda mu f g j")
    R = sp.zeros(16, 6)

    def add(column, left, right, coefficient):
        R[4*left+right, column] += coefficient

    # Generator order x,y,z,t; equations are exactly manuscript (NF2).
    add(0, 3, 3, 1); add(0, 1, 1, A); add(0, 2, 2, C)
    add(1, 3, 1, 1); add(1, 1, 3, 1); add(1, 2, 2, Z)
    add(2, 1, 2, 1); add(2, 2, 1, -1); add(2, 0, 0, -lam)
    add(3, 2, 3, 1); add(3, 3, 2, -1); add(3, 0, 0, -mu)
    for left, right in ((0, 1), (1, 0)):
        add(4, left, right, f)
        add(5, left, right, g)
    for left, right in ((0, 2), (2, 0)):
        add(4, left, right, g)
        add(5, left, right, j)
    add(4, 2, 0, -1); add(4, 0, 2, 1)
    add(5, 0, 1, -1); add(5, 1, 0, 1)
    sym_pairs = tuple(combinations_with_replacement(range(4), 2))
    S = sp.Matrix([[(R[4*i+k, c] + R[4*k+i, c])/2 for c in range(6)]
                   for i, k in sym_pairs])
    assert S[:, 2] * mu - S[:, 3] * lam == sp.zeros(10, 1)
    rows = [sym_pairs.index(pair) for pair in ((3, 3), (1, 3), (0, 0),
                                               (0, 1), (0, 2))]
    assert sp.factor(S.extract(rows, (0, 1, 2, 4, 5)).det()) == -lam*(f*j - g*g)
    assert sp.factor(S.extract(rows, (0, 1, 3, 4, 5)).det()) == -mu*(f*j - g*g)
    print("PASS: nil-flag symmetric rank exactly 5 if fj-g^2=1 and (lambda,mu)!=0.")


def verify_biln_zero_bracket_identification():
    """Return a small certificate; suitable for the main geometry checker."""
    q, b, c0, c1, c2 = sp.symbols("q b c0 c1 c2")
    # Common generator order is (v,u0,u1,u2)=(X3,X1,X2,X4).
    literature = sp.zeros(16, 6)

    def add(matrix, column, left, right, coefficient):
        matrix[4*left+right, column] += coefficient

    # BILN Table 7 lists the three horizontal equations in the order below.
    for column, left, right, square, central in (
            (0, 2, 1, 3, c0), (1, 3, 2, 1, c1), (2, 1, 3, 2, c2)):
        add(literature, column, left, right, 1)
        add(literature, column, right, left, q)
        add(literature, column, square, square, b)
        add(literature, column, 0, 0, central)
    for column, horizontal in ((3, 3), (4, 1), (5, 2)):
        add(literature, column, 0, horizontal, 1)
        add(literature, column, horizontal, 0, 1)

    def hesse_relations(c, d, lam, g):
        relations = sp.zeros(16, 6)
        for i in range(3):
            add(relations, i, 0, i+1, 1)
            add(relations, i, i+1, 0, 1)
            j, k = (i+1) % 3, (i+2) % 3
            add(relations, i+3, i+1, i+1, c)
            add(relations, i+3, j+1, k+1, d+lam)
            add(relations, i+3, k+1, j+1, d-lam)
            add(relations, i+3, 0, 0, g[i])
        return relations

    reordered = literature[:, [4, 5, 3, 1, 2, 0]]
    inverse = hesse_relations(b, (q+1)/2, (q-1)/2, (c1, c2, c0))
    assert all(sp.expand(value) == 0 for value in inverse - reordered)

    c, d, lam, g0, g1, g2 = sp.symbols("c d lambda g0 g1 g2")
    t = d-lam
    forward = reordered.subs({q:(d+lam)/t, b:c/t,
                               c0:g2/t, c1:g0/t, c2:g1/t})
    forward = forward * sp.diag(1, 1, 1, t, t, t)
    target = hesse_relations(c, d, lam, (g0, g1, g2))
    assert all(sp.cancel(value) == 0 for value in forward - target)

    # Every literature coefficient value gives six independent relations.
    # The three selected horizontal word coefficients are all 1.
    rows = [3, 1, 2, 4*2+1, 4*3+2, 4*1+3]
    assert literature.extract(rows, [3, 4, 5, 0, 1, 2]).det() == 1
    return {
        "status": "PASS",
        "source": "BILN arXiv:2511.08390v1 Table 7 / Remark 5.13",
        "generator_order": "(v,u0,u1,u2)=(X3,X1,X2,X4)",
        "inverse_coefficients": "c=b; d=(q+1)/2; lambda=(q-1)/2; g=(c1,c2,c0)",
        "forward_chart": "t=d-lambda != 0",
        "forward_coefficients": "q=(d+lambda)/t; b=c/t; (c0,c1,c2)=(g2,g0,g1)/t",
        "column_permutation_zero_based": [4, 5, 3, 1, 2, 0],
        "global_relation_minor": 1,
    }


if __name__ == "__main__":
    check_zero_horizontal_family()
    check_nil_flag_separation()
    print(verify_biln_zero_bracket_identification())
    print("All zero-horizontal-family geometry checks passed symbolically over Q.")
