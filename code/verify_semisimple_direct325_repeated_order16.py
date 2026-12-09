"""Normalized tensors, shears, quadratic presentations and the three rank-full order-16 strata."""

import json
from itertools import combinations, product

import sympy as sp
from flint import fmpz_mat

from semisimple_direct325_repeated_order16_supports import M, A, B, C, setup, ranked_masks
from verify_semisimple_direct321_bounded_spectra import CERTIFICATE, galois_rep
from verify_semisimple_direct323_simple_order16 import Z, X, occurs, reduce_field, same_relation


P = sp.Symbol('P', nonzero=True)


def normalized(values, mask):
    relations, orbits, data = setup(values)
    chosen = [i for i in range(len(orbits)) if mask & (1 << i)]
    pivots, degrees = [], []
    for i in chosen:
        word = orbits[i][2][0][0]
        degree = tuple(word.count(j) for j in range(4))
        if fmpz_mat(degrees + [degree]).rank() > len(pivots):
            degrees.append(degree)
            pivots.append(i)
    coeffs = [int(i in chosen) if i not in chosen or i in pivots else X[i] for i in range(len(orbits))]
    minors, matrices = [], []
    for c, rank in relations:
        rows, cols, table = data[c]
        matrix = sp.zeros(len(rows), len(cols))
        for (i, j), (index, phase) in table.items():
            matrix[i, j] = reduce_field(Z**phase * coeffs[index])
        matrices.append((rows, rank, matrix))
        if c <= 8:
            for rr, cc in product(combinations(range(len(rows)), rank+1), combinations(range(len(cols)), rank+1)):
                minor = reduce_field(matrix.extract(rr, cc).det())
                if minor and minor not in minors and -minor not in minors:
                    minors.append(minor)
    return pivots, minors, matrices


def confirm_presentation(matrices, values, presentation):
    """Prove equality of the native column span and the stated six relations over K[P,P^-1]."""
    expected = [{tuple('abcd'.index(i) for i in w): c for w, c in relation.items()} for relation in presentation]
    for words, rank, matrix in matrices:
        rows = [row for row in expected if set(row) <= set(words)]
        assert len(rows) == rank
        # Choose a row-coordinate which isolates each proposed relation. All cited scalars are units.
        isolated = []
        for row in rows:
            i = next(i for i, w in enumerate(words) if w in row and sum(w in other for other in rows) == 1)
            isolated.append(i)
        native = matrix.subs(values).applyfunc(reduce_field)
        for j in range(native.cols):
            for k, word in enumerate(words):
                combination = sum(native[i, j]*row.get(word, 0)/row[words[i]] for i, row in zip(isolated, rows))
                numerator, denominator = sp.fraction(sp.cancel(native[k, j]-combination))
                assert not reduce_field(numerator) and reduce_field(denominator) != 0
        # Rank is attained globally, even at every nonzero parameter of the family.
        found = False
        for columns in combinations(range(native.cols), rank):
            d = reduce_field(native.extract(isolated, columns).det())
            if d and len(sp.Poly(d, P).terms()) == 1:
                found = True
                break
        assert found


def verify_A():
    masks = ranked_masks(A)
    assert masks == [16511, 17363, 17388, 17391, 17404, 17407, 24559, 24572, 24575]
    # X10 represents bbcd. A shear kills X2 (abcd) if X10 is nonzero.
    assert all(mask & 4 for mask in masks if mask & (1 << 10))
    for mask in (17388, 17391, 17404, 17407):
        pivots, minors, matrices = normalized(A, mask)
        assert all(i in pivots for i in (2, 6, 14))
        substitutions = {}
        for i, val in [(3, Z), (5, Z), (7, -Z**7*X[9]), (8, -Z**7*X[9])]:
            assert occurs(minors, X[i]-val, substitutions)
            substitutions[X[i]] = val
        if mask == 17391:
            assert occurs(minors, X[1]-Z, {})
            assert occurs(minors, X[8]-Z**3, {X[1]: Z})
        if mask == 17404:
            assert occurs(minors, X[9]-1, substitutions)
        if mask == 17388:
            matrix_values = dict(substitutions)
            matrix_values[X[9]] = P
            matrix_values = {k: v.subs(X[9], P) for k, v in matrix_values.items()}
            assert all(not reduce_field(e.subs(matrix_values)) for e in minors)
            confirm_presentation(matrices, matrix_values, [
                {'ab': 1, 'ba': -P, 'dd': Z**2}, {'bc': 1, 'cb': Z},
                {'ac': 1, 'ca': -Z**5}, {'bd': Z**3, 'cc': Z**2, 'db': Z*P},
                {'ad': P, 'da': -Z**10}, {'cd': 1, 'dc': Z},
            ])
    # The changes of the aa coefficients X0,X4 under b -> b+h a.
    orbits = setup(A)[1]
    for target, expected in [((0, 0, 2, 3), X[2]-Z*X[7]), ((0, 2, 0, 3), X[5]+Z**6*X[8])]:
        delta = sum(Z**(phase//2)*X[i] for i, o in enumerate(orbits) for w, phase in o[2]
                    if w.count(1) == 1 and tuple(0 if j == 1 else j for j in w) == target)
        assert reduce_field(delta-expected) == 0


def verify_B():
    masks = ranked_masks(B)
    assert masks == [2032, 2047, 4095, 20223, 20447, 20463, 20471, 20475, 20477, 20479]
    assert all(mask & (1 << 9) for mask in masks if mask & (1 << 14))
    pivots, minors, matrices = normalized(B, 2032)
    assert pivots == [4, 6, 7]
    assert occurs(minors, X[5]**2-X[8], {}) and occurs(minors, X[8]-X[9], {})
    assert occurs(minors, X[10]-1, {}) and occurs(minors, X[9]**2-1, {X[10]: 1})
    for k in range(4):
        rho = Z**(4*k)
        factors = {X[5]: rho, X[8]: rho**2, X[9]: rho**2, X[10]: 1}
        assert all(not reduce_field(e.subs(factors)) for e in minors)
        confirm_presentation(matrices, factors, [
            {'bb': 1, 'cd': 1, 'dc': rho**2}, {'ab': 1, 'ba': -Z*rho},
            {'ac': 1, 'ca': -Z**5}, {'cc': 1, 'dd': 1}, {'bd': 1, 'db': rho},
            {'ad': 1, 'da': Z**5*rho**2},
        ])


def verify_C():
    assert ranked_masks(C) == [17392, 17407, 18431]
    pivots, minors, matrices = normalized(C, 17392)
    assert pivots == [4, 6, 14]
    for i, val in [(7, Z**5), (9, -Z**2), (8, -Z**2)]:
        values = {X[7]: Z**5, X[9]: -Z**2}
        values.pop(X[i], None)
        assert occurs(minors, X[i]-val, values)
    assert occurs(minors, X[5]**2+Z**2, {X[8]: -Z**2})
    for eps in (1, -1):
        factors = {X[5]: eps*Z**5, X[7]: Z**5, X[8]: -Z**2, X[9]: -Z**2}
        assert all(not reduce_field(e.subs(factors)) for e in minors)
        confirm_presentation(matrices, factors, [
            {'bb': 1, 'cc': 1}, {'ab': 1, 'ba': -eps*Z**6}, {'cd': 1, 'dc': -Z**13},
            {'ac': 1, 'ca': Z**6, 'dd': -Z**2}, {'bd': 1, 'db': -eps*Z**13}, {'ad': 1, 'da': -Z**3},
        ])


def low_supports(values):
    degrees = sorted({o[0] for o in setup(values)[1]})
    return [d for k in (1, 2) for d in combinations(degrees, k) if fmpz_mat(d).rank() == fmpz_mat(list(d)+[M]).rank()]


if __name__ == '__main__':
    verify_A()
    verify_B()
    verify_C()
    assert low_supports(A) == [((2,1,1),), ((0,1,3),(2,1,1)), ((1,3,0),(2,1,1))]
    assert low_supports(B) == []
    assert low_supports(C) == [((1,2,1),(3,0,1))]
    entries = json.loads(CERTIFICATE.read_text())['2,1,1']['galois_representatives']
    assert [(tuple(v), n) for q, v, n in entries if q == 16] == [(galois_rep(M, 16, value), 8) for value in (A,B,C)]
    print('PASS all 24 repeated order-16 reference spectra, rank-full Ore models, normalized shears and lower-rank supports')
