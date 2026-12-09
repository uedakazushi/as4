#!/usr/bin/env python3
"""Exact Koszul-filtration certificate for the singular Gram rank-three point.

The quadratic dual is reconstructed from the six primal relations over QQ.
Its entire finite multiplication is checked before a twelve-ideal right
Koszul filtration is verified over QQ(i).  No finite primal Hilbert test is
used to infer regularity; the filtration is an all-homological-degree proof.
"""
from itertools import product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix

FIELD = sp.QQ.algebraic_field(sp.I)
DIMS = (1, 4, 6, 4, 1)


def domain(matrix, field=FIELD):
    rows = {}
    for (i, j), value in matrix.todok().items():
        rows.setdefault(i, {})[j] = field.from_sympy(sp.expand(value))
    return DomainMatrix.from_dod(rows, matrix.shape, field)


def basis(matrix):
    if matrix.cols == 0:
        return matrix
    _, pivots = domain(matrix).rref()
    return matrix[:, pivots]


def span(matrices, rows):
    return basis(sp.Matrix.hstack(*matrices)) if matrices else sp.zeros(rows, 0)


def same_span(left, right):
    return (left.cols == right.cols == basis(left.row_join(right)).cols)


def kernel(matrix, field=sp.QQ):
    return domain(matrix, field).nullspace().to_Matrix().T


def relation_multiple_matrix(relations, degree):
    columns = []
    for pos in range(degree - 1):
        for left in product(range(4), repeat=pos):
            for right in product(range(4), repeat=degree-pos-2):
                for j in range(relations.cols):
                    column = sp.zeros(4**degree, 1)
                    for a, b in product(range(4), repeat=2):
                        value = relations[4*a+b, j]
                        if not value:
                            continue
                        index = 0
                        for letter in left+(a, b)+right:
                            index = 4*index+letter
                        column[index] += value
                    columns.append(column)
    return sp.Matrix.hstack(*columns)


def primal_relations():
    matrix = sp.zeros(16, 6)
    for col, (i, j, k) in enumerate([(1, 2, 3), (2, 3, 1), (3, 1, 2)]):
        matrix[i, col] = matrix[4*i, col] = 1
        matrix[4*j+k, col], matrix[4*k+j, col] = 1, -1
        matrix[0, col+3] = 1
        matrix[5*j, col+3] = matrix[5*k, col+3] = -1
    return matrix


def quadratic_dual_quotients():
    """Actual E=T(L)/(R^perp), not a truncated apolar surrogate."""
    R = primal_relations()
    dual = kernel(R.T)
    assert dual.shape == (16, 10)
    words = [tuple(range(1)), tuple(range(4)), (0, 1, 2, 3, 5, 10),
             (0, 1, 2, 3), (0,)]
    quotients = [sp.ones(1), sp.eye(4)]
    Q2 = R.T
    Q2 = Q2[:, words[2]].inv()*Q2
    quotients.append(Q2)
    Q3 = kernel(relation_multiple_matrix(dual, 3).T).T
    assert Q3.shape == (4, 64)
    Q3 = Q3[:, words[3]].inv()*Q3
    quotients.append(Q3)
    # Impose the remaining right-end quadratic relations on E3 tensor L.
    relations4 = sp.zeros(16, 160)
    for prefix, j, pair in product(range(16), range(10), range(16)):
        value = dual[pair, j]
        if value:
            word = 16*prefix+pair
            for row in range(4):
                relations4[4*row+word%4, 10*prefix+j] += Q3[row, word//4]*value
    P4 = kernel(relations4.T).T
    assert P4.shape == (1, 16)
    Q4 = P4*sp.kronecker_product(Q3, sp.eye(4))
    Q4 /= Q4[0, 0]
    quotients.append(Q4)
    relations5 = sp.zeros(4, 640)
    for prefix, j, pair in product(range(64), range(10), range(16)):
        value = dual[pair, j]
        if value:
            word = 16*prefix+pair
            relations5[word%4, 10*prefix+j] += Q4[0, word//4]*value
    assert domain(relations5, sp.QQ).rank() == 4
    # Hence E5=0, and E is generated in degree one, so all E_n for n>=5 vanish.
    return R, dual, words, quotients


def expected_left_product(a, degree):
    """Basis: 1; z,p,q,r; z²,zp,zq,zr,p²,q²; z³,z²p,z²q,z²r; z⁴."""
    if degree == 0:
        return a
    M = sp.zeros(DIMS[degree+1], DIMS[degree])
    if degree == 1:
        for i, j in product(range(4), repeat=2):
            if i == j == 0:
                M[0, j] += a[i]
            elif i == 0 or j == 0:
                M[max(i, j), j] += a[i]
            elif i == j:
                if i < 3:
                    M[i+3, j] += a[i]
                else:
                    M[0, j] -= 2*a[i]
                    M[4, j] -= a[i]
                    M[5, j] -= a[i]
            else:
                M[6-i-j, j] += sp.LeviCivita(i, j, 6-i-j)*a[i]
    elif degree == 2:
        M[:, 0] = a
        for i in range(1, 4):
            M[i, i] += a[0]
            M[0, i] -= sp.Rational(2, 3)*a[i]
            for j in range(1, 4):
                if i != j:
                    M[6-i-j, i] += sp.LeviCivita(j, i, 6-i-j)*a[j]
        for i in (1, 2):
            M[0, i+3] -= sp.Rational(2, 3)*a[0]
            for j in range(1, 4):
                if i != j:
                    M[j, i+3] -= a[j]
    elif degree == 3:
        M[0, 0] = a[0]
        for i in range(1, 4):
            M[0, i] = -sp.Rational(2, 3)*a[i]
    return M


def verify():
    R, dual, words, quotients = quadratic_dual_quotients()
    unit = sp.eye(4)
    products = {}
    for degree in range(4):
        for i in range(4):
            actual = quotients[degree+1][:, [i*4**degree+w for w in words[degree]]]
            expected = expected_left_product(unit[:, i], degree)
            assert actual == expected, (degree, i, actual, expected)
            products[degree, i] = actual
    # This also certifies the finite cyclic representation used in the
    # handwritten spanning/independence argument for (KF2).
    for degree in range(3):
        for column in range(dual.cols):
            operator = sp.zeros(DIMS[degree+2], DIMS[degree])
            for i, j in product(range(4), repeat=2):
                operator += dual[4*i+j, column]*products[degree+1, i]*products[degree, j]
            assert operator == sp.zeros(*operator.shape)
    # The full Frobenius pairing, including the nontrivial middle degree.
    pairing_ranks = []
    for degree in range(5):
        pair = sp.Matrix(DIMS[degree], DIMS[4-degree],
                         lambda i, j: quotients[4][0, words[degree][i]*4**(4-degree)+words[4-degree][j]])
        assert domain(pair, sp.QQ).rank() == DIMS[degree]
        pairing_ranks.append(DIMS[degree])
    assert all(quotients[4][0, 64*a+16*b+4*c+d] ==
               quotients[4][0, 64*d+16*a+4*b+c]
               for a, b, c, d in product(range(4), repeat=4))
    z, p, q, r = [unit[:, i] for i in range(4)]
    a, b, c, d = z-sp.I*p, z+sp.I*p, q-sp.I*r, q+sp.I*r
    generators = {
        '0': [], 'a': [a], 'b': [b], 'c': [c], 'd': [d],
        'P': [c, d], 'Q': [b, d], 'R': [a, b], 'S': [a, c],
        'T': [z, q, r], 'U': [p, q, r], 'm': [z, p, q, r],
    }
    choices = {
        'a': ('0', a, 'd'), 'd': ('0', d, 'b'),
        'b': ('0', b, 'c'), 'c': ('0', c, 'a'),
        'P': ('c', d, 'Q'), 'Q': ('b', d, 'R'),
        'R': ('a', b, 'S'), 'S': ('a', c, 'R'),
        'T': ('P', z, 'U'), 'U': ('P', p, 'T'),
        'm': ('T', p, 'm'),
    }
    def left(v, degree):
        return sum((v[i]*products[degree, i] for i in range(4)),
                   sp.zeros(DIMS[degree+1], DIMS[degree]))
    ideals = {name: [sp.zeros(1, 0)]+[
        span([left(v, degree) for v in vectors], DIMS[degree+1])
        for degree in range(4)] for name, vectors in generators.items()}
    report = []
    for name, (parent, v, target) in choices.items():
        assert ideals[parent][1].cols+1 == ideals[name][1].cols
        assert same_span(basis(ideals[parent][1].row_join(v)), ideals[name][1])
        # Equality in every nonzero degree of E, including degree four.
        colon = [sp.zeros(1, 0)]
        for degree in range(1, 4):
            preimage = kernel(left(v, degree).row_join(-ideals[parent][degree+1]), FIELD)
            colon.append(basis(preimage[:DIMS[degree], :]))
        colon.append(sp.ones(1))
        assert all(same_span(colon[e], ideals[target][e]) for e in range(5)), name
        report.append({'ideal': name, 'parent': parent, 'colon': target,
                       'Hilbert_dimensions': [M.cols for M in ideals[name]]})
    print(json.dumps({
        'status': 'PASS', 'field': 'QQ(i)', 'dual_Hilbert_dimensions': list(DIMS),
        'actual_quadratic_dual': True, 'degree_five_zero': True,
        'multiplication_formula_verified': True, 'quadratic_relation_operators_verified': True,
        'Frobenius_pairing_ranks': pairing_ranks,
        'cyclic_Frobenius_top': True, 'right_Koszul_filtration_size': len(generators),
        'filtration': report,
        'conclusion': 'E is Koszul by the finite filtration lemma; A=E! is Koszul AS-regular of dimension four.',
        'scope': 'Exact finite multiplication and all ideal colons; the standard double induction on Tor proves all homological degrees.'
    }, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    verify()
