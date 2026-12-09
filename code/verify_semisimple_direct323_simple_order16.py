"""Exact classification of the two simple order-16 reference spectra."""

import json
from itertools import combinations, product

import sympy as sp
from flint import fmpz_mat

from verify_semisimple_direct321_bounded_spectra import CERTIFICATE, galois_rep, quadratic_characters, koszul_positive
from semisimple_direct323_order16_supports import MULTIPLICITIES, WEIGHTS, blocks, residual_masks


Z = sp.Symbol('z')
PHI = Z**8 + 1
X = sp.symbols('x0:16')
ROWS = ((2, 1), (6, 2), (10, 2), (14, 1))


def reduce_field(value):
    return sp.rem(sp.expand(value), PHI, Z).expand()


def matrix_data(mask):
    orbits, tables = blocks(ROWS)
    chosen = [i for i in range(16) if mask & (1 << i)]
    pivots = []
    for i in chosen:
        if fmpz_mat([orbits[j][0] for j in pivots+[i]]).rank() > len(pivots):
            pivots.append(i)
    values = [int(i in chosen) if i not in chosen or i in pivots else X[i] for i in range(16)]
    matrices = {}
    minors = []
    for c, rank in ROWS:
        us, vs, entries = tables[c]
        matrix = sp.Matrix(4, 4, [reduce_field(Z**degree * values[i]) for i, degree in entries.values()])
        matrices[c] = (us, matrix)
        if c <= 8:
            for rr, cc in product(combinations(range(4), rank+1), repeat=2):
                equation = reduce_field(matrix.extract(rr, cc).det())
                if equation and equation not in minors and -equation not in minors:
                    minors.append(equation)
    return pivots, minors, matrices


def monomial_normalized_terms(value):
    terms = sp.Poly(reduce_field(value), *X).terms()
    if not any(c for d, c in terms):
        return [], []
    shift = tuple(min(d[i] for d, c in terms) for i in range(16))
    return [tuple(x-y for x, y in zip(d, shift)) for d, c in terms], [c for d, c in terms]


def occurs(equations, target, substitutions):
    """A necessary minor equals the target times a nonzero Laurent monomial."""
    powers, coeffs = monomial_normalized_terms(target)
    assert powers
    for equation in equations:
        d, c = monomial_normalized_terms(equation.subs(substitutions))
        if powers == d and all(not reduce_field(a*c[0] - b*coeffs[0]) for a, b in zip(coeffs, c)):
            return True
    return False


def relation_basis(matrices, substitutions):
    relations = []
    for c, rank in ROWS:
        words, source = matrices[c]
        matrix = source.subs(substitutions).applyfunc(reduce_field)
        indices = []
        for j in range(4):
            cols = indices + [j]
            if any(reduce_field(matrix.extract(rr, cols).det()) for rr in combinations(range(4), len(cols))):
                indices.append(j)
        assert len(indices) == rank
        relations.extend({w: matrix[i, j] for i, w in enumerate(words) if matrix[i, j]} for j in indices)
    return relations


def same_relation(actual, requested):
    words = sorted(actual)
    return words == sorted(requested) and all(not reduce_field(actual[w]*requested[words[0]] - requested[w]*actual[words[0]]) for w in words)


def seven_orbits():
    pivots, minors, matrices = matrix_data(2032)
    assert pivots == [4, 5, 6]
    assert occurs(minors, X[10]-1, {}) and occurs(minors, X[8]-X[9], {})
    assert occurs(minors, X[7]**2-X[9], {}) and occurs(minors, X[8]**2-1, {X[10]: 1})
    for power in range(4):
        rho = Z**(4*power)
        values = {X[7]: rho, X[8]: rho**2, X[9]: rho**2, X[10]: 1}
        assert all(not reduce_field(f.subs(values)) for f in minors)
        raw = relation_basis(matrices, values)
        expected = [{'bd': 1, 'db': rho**2, 'cc': 1}, {'cd': 1, 'dc': rho}, {'bb': 1, 'dd': 1},
                    {'ab': 1, 'ba': -Z**5}, {'ac': 1, 'ca': Z*rho}, {'ad': 1, 'da': Z**5*rho**2}]
        for f in expected:
            words = {tuple('abcd'.index(i) for i in w): a for w, a in f.items()}
            assert any(same_relation(row, words) for row in raw)


def cubic_dimension(relations):
    triples = {w: i for i, w in enumerate(product(range(4), repeat=3))}
    rows = []
    for i, side, relation in product(range(4), range(2), relations):
        entries = [(triples[(i,)+w if side == 0 else w+(i,)], c) for w, c in relation.items()]
        for shift in range(8):
            row = [0]*(64*8)
            for j, c in entries:
                for (power,), coefficient in sp.Poly(c, Z).terms():
                    degree = shift+power
                    row[8*j+degree%8] += int(coefficient)*(-1)**(degree//8)
            rows.append(row)
    matrix = fmpz_mat(rows)
    assert (matrix.nrows(), matrix.ncols(), matrix.rank()) == (384, 512, 336)
    return 64-336//8


def larger_orbits(mask):
    pivots, minors, matrices = matrix_data(mask)
    assert pivots == [0, 1, 4, 5]
    values = {}
    for i, val in [(8, -Z**6), (13, -Z**6), (10, -Z**4), (11, -Z), (2, Z**5), (12, Z**2)]:
        assert occurs(minors, X[i]-val, values)
        values[X[i]] = val
    if mask == 15679:
        assert occurs(minors, X[3]+Z, values)
        values[X[3]] = -Z
        assert all(not reduce_field(f.subs(values)) for f in minors)
        assert cubic_dimension(relation_basis(matrices, values)) == 22
    else:
        assert mask == 48575
        f = X[3]*Z**3-X[7]*Z
        assert occurs(minors, f+1, values) and occurs(minors, f-1, values)


def verify():
    admissible = [r for r in quadratic_characters(MULTIPLICITIES, 16, WEIGHTS) if koszul_positive(MULTIPLICITIES, 16, WEIGHTS, r)]
    assert admissible == [ROWS, ((2, 2), (6, 1), (10, 1), (14, 2))]
    masks = set().union(*(residual_masks(relations) for relations in admissible))
    orbits, _ = blocks(ROWS)
    representatives = [o[2][0][0] for o in orbits]
    permutation = []
    for w in representatives:
        shifted = tuple((i+1)%4 for i in w)
        permutation.append(representatives.index(min(shifted[n:]+shifted[:n] for n in range(4))))
    for representative in [2032, 15679, 48575]:
        mask = representative
        for _ in range(4):
            masks.remove(mask)
            mask = sum(1 << target for i, target in enumerate(permutation) if mask & (1 << i))
        assert mask == representative
    assert not masks
    seven_orbits()
    larger_orbits(15679)
    larger_orbits(48575)
    data = json.loads(CERTIFICATE.read_text())['1,1,1,1']['galois_representatives']
    assert [(tuple(v), n) for q, v, n in data if q == 16] == [(galois_rep(MULTIPLICITIES, 16, WEIGHTS), 2)]


if __name__ == '__main__':
    verify()
    print('PASS simple order 16: 12 support masks, four Clifford/Ore supports, 16 models per spectrum; exceptional H3=22')
