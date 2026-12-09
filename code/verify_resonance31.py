"""Exact certificates supporting the first (3,1) wall classification.

Assume the only quartic resonances are 1111 and 3100. The candidate space
then has the seven cyclic orbits constructed below. The computation does
not prove that this spectral assumption holds for arbitrary a,b. Boundary
exclusion uses explicit exponential-growth monomial quotients. The written
proof, including exhaustivity, is in research/proofs/RESONANCE31.tex.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

import sympy as sp


def main():
    a, b, r, z, eta = sp.symbols('a b r z eta', nonzero=True)
    u = sp.symbols('u0:7')
    lambdas = (a, a**-3, b, a**2/b)
    words = list(product(range(4), repeat=4))
    index = {w: j for j, w in enumerate(words)}
    representatives = [(0,)+tail for tail in permutations((1, 2, 3))]+[(0, 0, 0, 1)]
    w = sp.zeros(256, 1)
    for coefficient, rep in zip(u, representatives):
        current, value = rep, coefficient
        for _ in range(4):
            w[index[current]] = sp.factor(value)
            value *= -lambdas[current[-1]]
            current = current[-1:]+current[:-1]
        assert current == rep and sp.factor(value-coefficient) == 0
    for word in words:
        rotated = word[-1:]+word[:-1]
        assert sp.factor(w[index[rotated]]+lambdas[word[-1]]*w[index[word]]) == 0

    flatten = sp.Matrix(16, 16, list(w))
    groups = {'12': [1, 4], '13': [2, 8], '14': [3, 12],
              '23': [6, 9], '24': [7, 13], '34+11': [11, 14, 0]}
    target = [u[0]*u[5]-u[1]*u[3], u[1]*u[3]-u[2]*u[4],
              u[6]*(a**2*u[0]-u[3]), u[6]*(a**2*u[1]-u[5])]
    field = sp.QQ.frac_field(a, b)
    all_minors, blocks, covered = [], [], set()
    for name, columns in groups.items():
        rows = [i for i in range(16) if any(flatten[i, j] != 0 for j in columns)]
        block = flatten[rows, columns]
        minors = [sp.factor(block[list(rr), list(cc)].det())
                  for rr in combinations(range(len(rows)), 2)
                  for cc in combinations(range(len(columns)), 2)]
        all_minors.extend(minors)
        covered.update((i, j) for i in rows for j in columns)
        blocks.append({'name': name, 'rows_zero_based': rows, 'columns_zero_based': columns,
                       'matrix': [[str(x) for x in block.row(i)] for i in range(block.rows)],
                       'two_by_two_minors': list(map(str, minors))})
    assert all(flatten[i, j] == 0 for i in range(16) for j in range(16) if (i, j) not in covered)
    actual = sp.groebner(all_minors, *u, domain=field)
    expected = sp.groebner(target, *u, domain=field)
    assert all(actual.reduce(f)[1] == 0 for f in target)
    assert all(expected.reduce(f)[1] == 0 for f in all_minors)
    # The displayed minors themselves show only Laurent monomial units were
    # cancelled; the fraction-field ideal comparison does not add exceptions.
    for minor in all_minors:
        denominator = sp.denom(sp.cancel(minor))
        assert len(sp.Poly(denominator, a, b).terms()) == 1

    chart = {u[0]: 1, u[1]: r, u[2]: z, u[3]: a**2,
             u[4]: a**2*r/z, u[5]: a**2*r, u[6]: eta}
    assert all(sp.factor(f.subs(chart)) == 0 for f in target)
    wc = w.subs(chart).applyfunc(sp.factor)
    q = {'12': a**-1, '13': b*r/z, '14': z/(b*r),
         '23': -z, '24': -a**2/z, '34': -r}
    rho = -eta/a**2
    assert sp.factor(q['13']*q['14']) == 1
    assert sp.factor(q['12']**2*q['23']*q['24']) == 1
    computed_lambdas = (q['12']**-1, q['12']**3,
                        q['13']*q['23']/q['34'], q['14']*q['24']*q['34'])
    assert all(sp.factor(x-y) == 0 for x, y in zip(lambdas, computed_lambdas))
    rules = {(j, i): {(i, j): 1/q[str(i+1)+str(j+1)]} for i, j in combinations(range(4), 2)}
    rules[(3, 2)][(0, 0)] = -rho/q['34']

    @lru_cache(None)
    def normal(word):
        for slot in range(len(word)-1):
            pair = word[slot:slot+2]
            if pair in rules:
                out = {}
                for replacement, coefficient in rules[pair].items():
                    for term, value in normal(word[:slot]+replacement+word[slot+2:]).items():
                        out[term] = out.get(term, 0)+coefficient*value
                return {term: sp.factor(value) for term, value in out.items() if sp.factor(value) != 0}
        return {word: sp.Integer(1)}

    overlaps = {}
    for i, j, k in combinations(range(4), 3):
        source = (k, j, i)
        difference = {}
        for slot, sign in ((0, 1), (1, -1)):
            for replacement, coefficient in rules[source[slot:slot+2]].items():
                for term, value in normal(source[:slot]+replacement+source[slot+2:]).items():
                    difference[term] = difference.get(term, 0)+sign*coefficient*value
        assert all(sp.factor(value) == 0 for value in difference.values())
        overlaps[''.join(str(j+1) for j in source)] = '0'

    # Directly verify all three relation-space memberships, not just cyclicity.
    for slot in range(3):
        reduced = {}
        for word, coefficient in zip(words, wc):
            if coefficient == 0:
                continue
            pair = word[slot:slot+2]
            for replacement, value in rules.get(pair, {pair: 1}).items():
                term = word[:slot]+replacement+word[slot+2:]
                reduced[term] = reduced.get(term, 0)+coefficient*value
        assert all(sp.factor(value) == 0 for value in reduced.values())

    minors = {}
    triples = [((0*4+1)*4+2), ((0*4+1)*4+3), ((0*4+2)*4+3), ((1*4+2)*4+3)]
    for split in (1, 2, 3):
        matrix = sp.Matrix(4**split, 4**(4-split), list(wc))
        if split == 1:
            rows, columns = list(range(4)), triples
        elif split == 3:
            rows, columns = triples, list(range(4))
        else:
            rows = list(matrix.subs({a: 2, b: 3, r: 5, z: 7, eta: 11}).T.rref()[1])
            columns = list(matrix[rows, :].subs({a: 2, b: 3, r: 5, z: 7, eta: 11}).rref()[1])
            assert len(rows) == len(columns) == 6
        det = sp.factor(matrix[rows, columns].det())
        assert det != 0
        numerator, denominator = sp.cancel(det).as_numer_denom()
        assert len(sp.Poly(numerator, a, b, r, z, eta).terms()) == 1
        assert len(sp.Poly(denominator, a, b, r, z, eta).terms()) == 1
        minors[str(split)] = {'rows': rows, 'columns': columns, 'determinant': str(det)}

    # With u6 != 0 the rank equations impose u3=a^2*u0,u5=a^2*u1.
    # If any of u0,u1,u2,u4 vanishes, one of these four coordinate faces
    # contains the point. Every relation then vanishes in a fixed monomial
    # quotient having two freely concatenable words of the same degree.
    faces = [
        ('u0=u2=0', {u[0]: 0, u[2]: 0}, 1, {(0, 0), (2, 0), (0, 3), (3, 2)}, (0, 2, 3)),
        ('u0=u4=0', {u[0]: 0, u[4]: 0}, 0, {(1, 1), (2, 1), (1, 3), (3, 2)}, (1, 2, 3)),
        ('u1=u2=0', {u[1]: 0, u[2]: 0}, 0, {(1, 1), (1, 2), (3, 1), (2, 3)}, (1, 3, 2)),
        ('u1=u4=0', {u[1]: 0, u[4]: 0}, 1, {(0, 0), (0, 2), (3, 0), (2, 3)}, (0, 3, 2)),
    ]
    boundaries = []
    special = flatten.subs({u[3]: a**2*u[0], u[5]: a**2*u[1]})
    for name, substitution, killed, forbidden, cycle in faces:
        matrix = special.subs(substitution)
        for row in range(16):
            for column, pair in enumerate(product(range(4), repeat=2)):
                if killed not in pair and pair not in forbidden:
                    assert matrix[row, column] == 0
        i, j, k = cycle
        free_words = [(j, j, k, i), (j, k, k, i)]
        for word in free_words:
            assert word.count(i) == 1 and word[-1] == i
        for left, right in product(free_words, repeat=2):
            word = left+right
            assert all(word[pos:pos+2] not in forbidden for pos in range(7))
        boundaries.append({'face': name, 'kill_generator': killed+1,
            'forbidden_words': [''.join(str(j+1) for j in w) for w in sorted(forbidden)],
            'free_degree_four_words': [''.join(str(j+1) for j in w) for w in free_words],
            'relation_images': 'all zero; degree 4n has at least 2^n independent words'})

    c = sp.symbols('c', nonzero=True)
    quantum_q = {'12': c/a**3, '13': b*r/z, '14': a**2*z/(b*r*c),
                 '23': -z, '24': -c/z, '34': -r}
    quantum_chart = {u[0]: 1, u[1]: r, u[2]: z, u[3]: c,
                     u[4]: r*c/z, u[5]: r*c, u[6]: 0}
    assert all(sp.factor(f.subs(quantum_chart)) == 0 for f in target)
    # Recover all six quantum relation directions directly from contractions.
    quantum_matrix = flatten.subs(quantum_chart)
    for name, columns in groups.items():
        if name == '34+11':
            columns = columns[:2]
            name = '34'
        for row in range(16):
            assert sp.factor(quantum_matrix[row, columns[1]]
                             + quantum_q[name]*quantum_matrix[row, columns[0]]) == 0
    quantum_lambdas = (1/(quantum_q['12']*quantum_q['13']*quantum_q['14']),
                       quantum_q['12']/(quantum_q['23']*quantum_q['24']),
                       quantum_q['13']*quantum_q['23']/quantum_q['34'],
                       quantum_q['14']*quantum_q['24']*quantum_q['34'])
    assert all(sp.factor(x-y) == 0 for x, y in zip(lambdas, quantum_lambdas))
    swap = {b: a**2/b, r: 1/r, z: c/z}
    transformed = {key: value.subs(swap, simultaneous=True) for key, value in quantum_q.items()}
    assert sp.factor(transformed['12']-quantum_q['12']) == 0
    assert sp.factor(transformed['13']-quantum_q['14']) == 0
    assert sp.factor(transformed['14']-quantum_q['13']) == 0
    assert sp.factor(transformed['23']-quantum_q['24']) == 0
    assert sp.factor(transformed['24']-quantum_q['23']) == 0
    assert sp.factor(transformed['34']*quantum_q['34']) == 1

    report = {'status': 'PASS', 'scope': 'Finite rank, PBW, Frobenius and growth-quotient certificates supporting the written exact-first-wall classification; not global AS4 coverage.',
        'spectral_assumption': 'Only quartic resonances 1111 and 3100; lambda=(a,a^-3,b,a^2/b).',
        'coefficient_ring': 'Q[a^+-1,b^+-1,u0,...,u6]; open chart also inverts r,z,eta.',
        'orbit_representatives_one_based': [''.join(str(j+1) for j in rep) for rep in representatives],
        'cyclic_recurrence': 'coefficient(tau(word))=-lambda_last*coefficient(word)',
        'blocks': blocks, 'rank_one_equations': list(map(str, target)),
        'open_chart': {str(key): str(value) for key, value in chart.items()},
        'q_parameters': {key: str(value) for key, value in q.items()}, 'rho': str(rho),
        'diamond_overlaps': overlaps, 'all_three_relation_memberships': 'zero',
        'flattening_nonzero_minors': minors,
        'minor_selection_note': 'One rational point selects indices only; displayed Laurent monomial determinants certify every chart parameter.',
        'boundary_exclusion': boundaries,
        'quantum_chart': {str(key): str(value) for key, value in quantum_chart.items()},
        'quantum_q_parameters': {key: str(value) for key, value in quantum_q.items()},
        'spectral_swap': '(a,b,r,z,c) -> (a,a^2/b,1/r,c/z,c); c=a^2 on nonzero-deformation branch',
        'remaining': 'Separate-reader audit, novelty and all other resonance/nonsemisimple strata.'}
    out = Path(__file__).resolve().parents[1]/'certificates/resonance31_certificate.json'
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: RES31 rank equations, regular charts, four exponential boundaries and spectral swap')


if __name__ == '__main__':
    main()
