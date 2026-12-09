"""Exact finite certificates for the generic determinant-minus-one stratum.

The exhaustive classification, orbit reduction and group calculations are
written in research/proofs/DETMINUS1.tex. Support enumeration is exhaustive
Boolean arithmetic, not sampling of algebra parameters. All regular charts
are checked symbolically over Laurent parameter rings containing i.
"""
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from verify_resonance22 import tensor, WORDS, INDEX
from verify_qv import rules as qv_rules


def main():
    a, c, r, d = sp.symbols('a c r d', nonzero=True)
    x, y, z, t = sp.symbols('x y z t')
    la = (a, -a, sp.I/a, -sp.I/a)
    allowed = {(2, 0, 1, 1), (0, 2, 1, 1), (1, 1, 2, 0), (1, 1, 0, 2)}
    seen, reps = set(), []
    for word in WORDS:
        if tuple(word.count(i) for i in range(4)) not in allowed or word in seen:
            continue
        reps.append(word)
        current = word
        for _ in range(4):
            seen.add(current)
            current = current[-1:]+current[:-1]
    u = sp.symbols('u0:12')
    assert len(reps) == 12
    w = tensor(la, reps, u)
    matrix = sp.Matrix(16, 16, list(w))
    groups = [([11, 14], [0, 5]), ([0, 5], [11, 14]),
              ([1, 4], [10, 15]), ([10, 15], [1, 4]),
              ([3, 6, 9, 12], [2, 7, 8, 13]), ([2, 7, 8, 13], [3, 6, 9, 12])]
    blocks = [matrix[rr, cc] for rr, cc in groups]
    assert (blocks[1]-a*a*blocks[0].T).applyfunc(sp.factor) == sp.zeros(2)
    assert (blocks[3]+blocks[2].T/(a*a)).applyfunc(sp.factor) == sp.zeros(2)
    assert (blocks[5]-sp.I*blocks[4].T).applyfunc(sp.factor) == sp.zeros(4)
    covered = {(i, j) for rr, cc in groups for i in rr for j in cc}
    assert all(matrix[i, j] == 0 for i in range(16) for j in range(16) if (i, j) not in covered)
    mixed = blocks[4]
    links = [((3, 3), (0, 1)), ((2, 3), (1, 1)), ((2, 2), (1, 0)), ((3, 2), (0, 0))]
    constants = [sp.I/a, 1/a, -sp.I/a, -1/a]
    assert all(sp.factor(mixed[left]-value*mixed[right]) == 0
               for (left, right), value in zip(links, constants))
    assert sp.factor(constants[0]*constants[2]+constants[1]*constants[3]) == 0
    assert sp.factor(constants[0]*constants[2]) != 0
    covers = [(set([0, 1, 2, 4, 5, 6]), {1, 3}), (set([0, 1, 3, 4, 7, 8]), {1, 2}),
              (set([10, 11, 2, 5, 6, 9]), {0, 3}), (set([10, 11, 3, 7, 8, 9]), {0, 2})]
    exceptions = [set([0, 10, 3, 6]), set([1, 2, 8, 9])]
    support_report = []
    for pp in product((0, 1), repeat=4):
        for qq in product((0, 1), repeat=4):
            if not any(pp) or not any(qq):
                continue
            active_entry = lambda pair: pp[pair[0]]*qq[pair[1]]
            if any(active_entry(left) != active_entry(right) for left, right in links):
                continue
            if all(pp+qq):  # impossible by the product-of-four-links sign contradiction
                continue
            active = set()
            for i, j in product(range(4), repeat=2):
                if active_entry((i, j)):
                    active.update(k for k in range(12) if u[k] in mixed[i, j].free_symbols)
            face = matrix.subs({u[k]: 0 for k in range(12) if k not in active})
            cover = next(((bound, free) for bound, free in covers if active <= bound), None)
            if cover is not None:
                bound, free = cover
                for row in range(16):
                    for column, word in enumerate(product(range(4), repeat=2)):
                        if set(word) <= free:
                            assert face[row, column] == 0
                conclusion = {'free_generators_one_based': [i+1 for i in sorted(free)]}
            else:
                assert active in exceptions
                for block in (face[groups[0][0], groups[0][1]], face[groups[2][0], groups[2][1]]):
                    det = sp.factor(block.det())
                    assert det != 0
                    assert len(sp.Poly(sp.fraction(det)[0], *u).terms()) == 1
                conclusion = {'s': 2, 't': 2, 'total_rank': 10}
            support_report.append({'p_support': pp, 'q_support': qq, 'active_coefficients': sorted(active), 'exclusion': conclusion})
    assert len(support_report) == 26

    open_sub = {u[0]: 0, u[1]: 0, u[9]: 0, u[10]: 0, u[2]: 1, u[3]: r,
                u[6]: c/a, u[8]: r*c/a, u[4]: x, u[5]: y, u[7]: z, u[11]: t}
    wo = w.subs(open_sub)
    mo = mixed.subs(open_sub)
    rank_minors = [sp.factor(mo[list(rr), list(cc)].det())
                   for rr in combinations(range(4), 3) for cc in combinations(range(4), 3)]
    boundary_polys = [sp.factor(f.subs(c, 0)) for f in rank_minors]
    actual = sp.groebner(boundary_polys, x, y, z, t, domain=sp.QQ_I.frac_field(a, r))
    assert actual == sp.groebner([x, y*y, z*z, t], x, y, z, t, domain=sp.QQ_I.frac_field(a, r))
    boundary = sp.Matrix(16, 16, list(wo.subs({c: 0, x: 0, y: 0, z: 0, t: 0})))
    forbidden = {(0, 1), (2, 0), (1, 2), (2, 2)}
    for row in range(16):
        for col, word in enumerate(product(range(4), repeat=2)):
            if 3 not in word and word not in forbidden:
                assert boundary[row, col] == 0
    free = [(0, 0, 2, 1), (0, 2, 1, 1)]
    for left, right in product(free, repeat=2):
        word = left+right
        assert all(word[i:i+2] not in forbidden for i in range(7))
    # Projections of both cross-relation spaces onto VU are invertible on c*r != 0.
    assert sp.factor(mo[[0, 1], [2, 3]].det()) == c*r/a**2
    opposite = blocks[5].subs(open_sub)
    assert sp.factor(opposite[[0, 1], [2, 3]].det()) == -c*r/a**2

    # The sole nontrivial spectral relabeling between s=0,t=1 charts.
    perm = (1, 0, 3, 2)
    action = {a: -a, c: 1/c, r: 1/r, x: sp.I*t/(r*c), y: sp.I*z/(r*c),
              z: -sp.I*y/(r*c), t: -sp.I*x/(r*c)}
    swapped = sp.Matrix([wo[INDEX[tuple(perm[i] for i in word)]] for word in WORDS])
    assert (swapped-r*c*wo.subs(action, simultaneous=True)).applyfunc(sp.factor) == sp.zeros(256, 1)

    charts = [('I+', a, sp.I, 1, 0, 0, -1/a), ('I-', a, -sp.I, 1, 0, 0, -1/a)]
    charts += [('II'+str(eps), a, a*d*d, 0, d, eps*d, 0) for eps in (1, -1)]
    charts += [('III'+str(eps), eps/d**2, sp.Integer(eps), 1, d, eps*d, 0) for eps in (1, -1)]
    charts += [('IV'+str(eps), eps/d**2, sp.Integer(eps), 0, d, -eps*d, 1) for eps in (1, -1)]
    change = sp.Matrix([[1, sp.I], [1, -sp.I]])
    inverse = change.inv()
    chart_report = []
    for name, aa, cc, xx, yy, zz, tt in charts:
        substitution = {c: cc, r: 1, x: xx, y: yy, z: zz, t: tt}
        wc = wo.subs(substitution).subs(a, aa)
        assert all(sp.factor(f.subs(substitution).subs(a, aa)) == 0 for f in rank_minors)
        old_rules = {(1, 0): {(0, 1): -1/cc}, (3, 3): {(2, 2): -sp.Integer(1)},
            (2, 0): {(0, 2): -sp.I*aa*yy, (1, 3): aa*tt},
            (2, 1): {(0, 3): -aa*xx/cc, (1, 2): -aa*yy/cc},
            (3, 0): {(0, 3): sp.I*aa*zz, (1, 2): sp.I*aa*tt},
            (3, 1): {(0, 2): sp.I*aa*xx/cc, (1, 3): -aa*zz/cc}}
        for slot in range(3):
            reduced = {}
            for word, coefficient in zip(WORDS, wc):
                pair = word[slot:slot+2]
                for replacement, value in old_rules.get(pair, {pair: 1}).items():
                    term = word[:slot]+replacement+word[slot+2:]
                    reduced[term] = reduced.get(term, 0)+coefficient*value
            assert all(sp.factor(value) == 0 for value in reduced.values())
        rules = {(1, 0): old_rules[1, 0], (3, 2): {(2, 3): -sp.Integer(1)}}
        for vi, ui in product(range(2), repeat=2):
            terms = {}
            for vold in range(2):
                for (uk, vl), coefficient in old_rules[vold+2, ui].items():
                    for vnew in range(2):
                        key = (uk, vnew+2)
                        terms[key] = terms.get(key, 0)+change[vi, vold]*coefficient*inverse[vl-2, vnew]
            rules[vi+2, ui] = {key: sp.factor(value) for key, value in terms.items() if sp.factor(value) != 0}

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

        for i, j, k in combinations(range(4), 3):
            source, difference = (k, j, i), {}
            for slot, sign in ((0, 1), (1, -1)):
                for replacement, coefficient in rules[source[slot:slot+2]].items():
                    for term, value in normal(source[:slot]+replacement+source[slot+2:]).items():
                        difference[term] = difference.get(term, 0)+sign*coefficient*value
            assert all(sp.factor(value) == 0 for value in difference.values())
        dets = {}
        for split, rank in ((1, 4), (2, 6), (3, 4)):
            mat = sp.Matrix(4**split, 4**(4-split), list(wc))
            sample = {a: 2, d: 3}
            rows = list(mat.subs(sample).T.rref()[1])
            columns = list(mat[rows, :].subs(sample).rref()[1])
            assert len(rows) == len(columns) == rank
            det = sp.factor(mat[rows, columns].det())
            for polynomial in sp.cancel(det).as_numer_denom():
                assert len(sp.Poly(polynomial, a, d).terms()) == 1
            dets[str(split)] = {'rows': rows, 'columns': columns, 'determinant': str(det)}
        chart_report.append({'name': name, 'a_c_x_y_z_t': list(map(str, (aa, cc, xx, yy, zz, tt))),
            'all_rank_three_minors': 'zero', 'all_three_memberships': 'zero', 'four_PBW_overlaps': 'zero',
            'flattening_minors': dets,
            'rules_in_PBW_basis': {str(key): {str(k): str(v) for k, v in value.items()} for key, value in rules.items()}})

    h = sp.symbols('h', nonzero=True)
    identifications = []
    for family in ('Q', 'V'):
        aa, cc, dd = h*h, sp.Integer(1 if family == 'Q' else -1), -1/h if family == 'Q' else sp.I/h
        source_rules = {(1, 0): {(0, 1): -1/cc}, (3, 3): {(2, 2): -sp.Integer(1)},
            (2, 0): {(0, 2): -sp.I*aa*dd},
            (2, 1): {(0, 3): -aa/cc, (1, 2): -aa*dd/cc},
            (3, 0): {(0, 3): sp.I*aa*cc*dd},
            (3, 1): {(0, 2): sp.I*aa/cc, (1, 3): -aa*dd}}
        images = ([{0: 1}, {1: h*(1-sp.I)/2}, {2: 1, 3: -sp.I}, {2: sp.I, 3: -1}]
                  if family == 'Q' else
                  [{1: 1}, {0: -h*(1-sp.I), 1: h*(1-sp.I)/2}, {2: 1, 3: -sp.I}, {2: sp.I, 3: -1}])
        image_matrix = sp.Matrix(4, 4, lambda i, j: images[j].get(i, 0))
        assert sp.factor(image_matrix.det()) != 0
        target_rules = qv_rules(family, h)
        for pair, rhs in source_rules.items():
            relation = {pair: sp.Integer(1)}
            for word, coefficient in rhs.items():
                relation[word] = relation.get(word, 0)-coefficient
            reduced = {}
            for word, coefficient in relation.items():
                for i, ci in images[word[0]].items():
                    for j, cj in images[word[1]].items():
                        for term, value in target_rules.get((i, j), {(i, j): 1}).items():
                            reduced[term] = reduced.get(term, 0)+coefficient*ci*cj*value
            assert all(sp.factor(value) == 0 for value in reduced.values())
        identifications.append({'family': family, 'd': str(dd), 'column_image_matrix': str(image_matrix),
                                'determinant': str(sp.factor(image_matrix.det())), 'all_six_relations': 'zero'})
    sample = [2, -2, sp.I/2, -sp.I/2]
    resonances = [alpha for alpha in product(range(5), repeat=4) if sum(alpha) == 4
                  and sp.simplify(sp.prod(value**n for value, n in zip(sample, alpha))) == 1]
    assert set(resonances) == allowed
    report = {'status': 'PASS', 'scope': 'Finite support/rank/PBW/Frobenius/isomorphism certificates for lambda=(a,-a,i/a,-i/a), a^4 != +/-1 only.',
              'ring': 'Q(i)[a^+-1,u0,...,u11]; open chart also inverts r,c; final charts invert a,d.',
              'representatives': [''.join(str(i+1) for i in rep) for rep in reps],
              'blocks': [{'rows': rr, 'columns': cc, 'matrix': [[str(v) for v in block.row(i)] for i in range(block.rows)]}
                         for (rr, cc), block in zip(groups, blocks)],
              'all_26_rank_one_supports': support_report,
              'open_rank_three_minors': list(map(str, rank_minors)),
              'c_zero_boundary_ideal': ['x', 'y^2', 'z^2', 't'], 'c_zero_free_words_one_based': ['1132', '1322'],
              'spectral_relabeling': {str(key): str(value) for key, value in action.items()},
              'relabeling_tensor_normalization': 'r*c', 'eight_regular_charts': chart_report,
              'Q_V_identifications': identifications, 'exact_spectral_example_a_2': resonances,
              'minor_note': 'Rational points choose indices only; every final minor is a nonzero Laurent monomial.',
              'remaining': 'Separate-reader audit, novelty, a^4=+/-1 and all other spectral strata.'}
    out = Path(__file__).resolve().parents[1]/'certificates/detminus1_certificate.json'
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: DETMINUS1 26 supports, eight regular charts, spectral relabeling and Q/V identification')


if __name__ == '__main__':
    main()
