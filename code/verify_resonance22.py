"""Exact finite certificates for the paired (2,2) resonance theorem.

General growth/exhaustivity arguments are in research/proofs/RESONANCE22.tex.
All computations are symbolic over Laurent parameter rings; rational samples
only choose minor indices or illustrate the exact spectral assumption.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sympy as sp

WORDS = list(product(range(4), repeat=4))
INDEX = {w: i for i, w in enumerate(WORDS)}
SQUAREFREE = [(0,)+p for p in permutations((1, 2, 3))]


def tensor(lambdas, representatives, coefficients):
    out = sp.zeros(256, 1)
    for rep, coefficient in zip(representatives, coefficients):
        word, value = rep, coefficient
        while True:
            out[INDEX[word]] = sp.factor(value)
            value *= -lambdas[word[-1]]
            word = word[-1:]+word[:-1]
            if word == rep:
                break
        assert sp.factor(value-coefficient) == 0
    for word in WORDS:
        assert sp.factor(out[INDEX[word[-1:]+word[:-1]]]
                         + lambdas[word[-1]]*out[INDEX[word]]) == 0
    return out


def main():
    a, b, c, r, z, eta = sp.symbols('a b c r z eta', nonzero=True)
    u = sp.symbols('u0:6')
    d, e, p, q = sp.symbols('d e p q')
    groups = [([6, 9], [3, 12]), ([7, 13], [2, 8]),
              ([2, 8], [7, 13]), ([3, 12], [6, 9]),
              ([1, 4, 11, 14], [1, 4, 11, 14]),
              ([0, 5, 10, 15], [0, 5, 10, 15])]
    reports = []
    for eps in (1, -1):
        lambdas = (a, eps/a, b, eps/b)
        reps = SQUAREFREE+[(0, 0, 1, 1), (2, 2, 3, 3)]
        coefficients = list(u)+[d, e]
        if eps == 1:
            reps += [(0, 1, 0, 1), (2, 3, 2, 3)]
            coefficients += [p, q]
        w = tensor(lambdas, reps, coefficients)
        matrix = sp.Matrix(16, 16, list(w))
        covered = {(i, j) for rr, cc in groups for i in rr for j in cc}
        assert all(matrix[i, j] == 0 for i in range(16) for j in range(16)
                   if (i, j) not in covered)
        blocks = [matrix[rr, cc] for rr, cc in groups]
        # Opposite cross blocks have the same rank, for every nonzero a,b.
        assert (a*b*blocks[1].T-blocks[2]).applyfunc(sp.factor) == sp.zeros(2)
        assert (eps*a/b*blocks[0].T-blocks[3]).applyfunc(sp.factor) == sp.zeros(2)
        cross_equations = [u[0]*u[5]-u[2]*u[4], u[1]*u[3]-u[2]*u[4]]
        for block in blocks[:4]:
            det = sp.factor(block.det())
            assert any(sp.factor(det/f) in (b/a**2, -b/a**2, 1/a**2/b,
                        -1/a**2/b, b, -b, 1/b, -1/b) for f in cross_equations)
        # The two d/e square contributions have disjoint, invertible 2x2 blocks.
        assert sp.factor(blocks[5][:2, :2].det()) == -d**2/a**2
        assert sp.factor(blocks[5][2:, 2:].det()) == -e**2/b**2
        report = {'epsilon': eps, 'candidate_dimension': len(reps),
            'representatives': [''.join(str(j+1) for j in rep) for rep in reps],
            'blocks': [{'rows': rr, 'columns': cc,
                        'matrix': [[str(v) for v in block.row(i)] for i in range(block.rows)]}
                       for (rr, cc), block in zip(groups, blocks)],
            'cross_rank_one_equations': list(map(str, cross_equations))}
        if eps == 1:
            central = blocks[4].subs({d: 0, e: 0})
            aa, bb, dd = central[:2, :2], central[:2, 2:], central[2:, 2:]
            assert sp.factor(bb.det()-(u[1]*u[3]-u[0]*u[5])/a) == 0
            schur = (dd-bb.T*aa.inv()*bb).applyfunc(sp.factor)
            report['schur_complement_p_nonzero'] = [[str(v) for v in schur.row(i)] for i in range(2)]
            special = matrix.subs({d: 0, e: 0, q: 0, u[3]: c*u[0], u[5]: c*u[1], a: c**2})
            boundaries = []
            for zero, cycle in [((0, 2), (0, 2, 3)), ((0, 4), (1, 2, 3)),
                                ((1, 2), (1, 3, 2)), ((1, 4), (0, 3, 2))]:
                face = special.subs({u[j]: 0 for j in zero})
                forbidden = {divmod(j, 4) for j in range(16)
                             if any(face[i, j] != 0 for i in range(16))}
                i, j, k = cycle
                free = [(i, i, j, k), (i, j, j, k)]
                for left, right in product(free, repeat=2):
                    word = left+right
                    assert all(word[t:t+2] not in forbidden for t in range(7))
                boundaries.append({'zero_coefficients': [str(u[j]) for j in zero],
                    'forbidden_pairs': [''.join(str(j+1) for j in word) for word in sorted(forbidden)],
                    'free_degree_four_words': [''.join(str(j+1) for j in word) for word in free]})
            report['four_boundaries'] = boundaries
        quantum = {u[0]: 1, u[1]: r, u[2]: z, u[3]: c, u[4]: r*c/z, u[5]: r*c,
                   d: 0, e: 0, p: 0, q: 0}
        qq = {(0, 1): eps*c/a, (0, 2): b*r/z, (0, 3): eps*z/(b*r*c),
              (1, 2): -z, (1, 3): -c/z, (2, 3): -r}
        qm = matrix.subs(quantum)
        for (i, j), value in qq.items():
            assert all(sp.factor(qm[row, 4*j+i]+value*qm[row, 4*i+j]) == 0 for row in range(16))
        actual_lambdas = [1/(qq[0, 1]*qq[0, 2]*qq[0, 3]), qq[0, 1]/(qq[1, 2]*qq[1, 3]),
                          qq[0, 2]*qq[1, 2]/qq[2, 3], qq[0, 3]*qq[1, 3]*qq[2, 3]]
        assert all(sp.factor(x-y) == 0 for x, y in zip(actual_lambdas, lambdas))
        report['quantum_parameters'] = {str(key): str(value) for key, value in qq.items()}
        # Full generator action on the normalized tensor, including all entries.
        params = [1, r, z, c, r*c/z, r*c]
        extra_reps = [(0, 1, 0, 1), (2, 3, 2, 3)] if eps == 1 else []
        base = tensor(lambdas, SQUAREFREE+extra_reps, params+([p, q] if eps == 1 else []))
        actions = [((1, 0, 2, 3), (eps/a, b, r, -b*r/z, eps/c), (p/c, -a*q/c)),
                   ((0, 1, 3, 2), (a, eps/b, 1/r, c/z, c), (p/r, -q/(b*r))),
                   ((2, 3, 0, 1), (b, a, -eps*c/a, -eps*b*c*r/z, -eps*b*r), (q, p))]
        action_report = []
        for perm, values, alternating in actions:
            substituted = {a: values[0], b: values[1], r: values[2], z: values[3], c: values[4]}
            if eps == 1:
                substituted.update({p: alternating[0], q: alternating[1]})
            norm = base[INDEX[tuple(perm[j] for j in (0, 1, 2, 3))]]
            for word in WORDS:
                assert sp.factor(base[INDEX[tuple(perm[j] for j in word)]]/norm
                                 - base[INDEX[word]].subs(substituted, simultaneous=True)) == 0
            action_report.append({'permutation': [j+1 for j in perm], 'normalization': str(norm),
                                  'parameters_a_b_r_z_c': list(map(str, values)),
                                  'p_q': list(map(str, alternating)) if eps == 1 else [0, 0]})
        report['permutation_generators'] = action_report
        # Exact finite example of the assumed resonance set, not a genericity proof.
        sample = [sp.Rational(2), sp.Rational(eps, 2), sp.Rational(3), sp.Rational(eps, 3)]
        resonances = [alpha for alpha in product(range(5), repeat=4) if sum(alpha) == 4
                      and sp.prod(x**n for x, n in zip(sample, alpha)) == 1]
        assert set(resonances) == {(1, 1, 1, 1), (2, 2, 0, 0), (0, 0, 2, 2)}
        report['exact_spectral_example'] = {'lambdas': list(map(str, sample)), 'resonances': resonances}
        reports.append(report)

    # The nonzero p chart. The q chart is obtained by the verified pair exchange.
    la = (c**2, c**-2, b, 1/b)
    wc = tensor(la, SQUAREFREE+[(0, 1, 0, 1)], [1, r, z, c, r*c/z, r*c, eta])
    qq = {(0, 1): 1/c, (0, 2): b*r/z, (0, 3): z/(b*r*c),
          (1, 2): -z, (1, 3): -c/z, (2, 3): -r}
    rules = {(j, i): {(i, j): 1/value} for (i, j), value in qq.items()}
    rules[3, 2][0, 1] = -eta/r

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
        source, difference = (k, j, i), {}
        for slot, sign in ((0, 1), (1, -1)):
            for replacement, coefficient in rules[source[slot:slot+2]].items():
                for term, value in normal(source[:slot]+replacement+source[slot+2:]).items():
                    difference[term] = difference.get(term, 0)+sign*coefficient*value
        assert all(sp.factor(value) == 0 for value in difference.values())
        overlaps[str(source)] = 'zero'
    for slot in range(3):
        reduced = {}
        for word, coefficient in zip(WORDS, wc):
            pair = word[slot:slot+2]
            for replacement, value in rules.get(pair, {pair: 1}).items():
                term = word[:slot]+replacement+word[slot+2:]
                reduced[term] = reduced.get(term, 0)+coefficient*value
        assert all(sp.factor(value) == 0 for value in reduced.values())
    minors = {}
    for split, expected_rank in ((1, 4), (2, 6), (3, 4)):
        matrix = sp.Matrix(4**split, 4**(4-split), list(wc))
        sample = {c: 2, b: 3, r: 5, z: 7, eta: 11}
        rows = list(matrix.subs(sample).T.rref()[1])
        columns = list(matrix[rows, :].subs(sample).rref()[1])
        assert len(rows) == len(columns) == expected_rank
        det = sp.factor(matrix[rows, columns].det())
        for polynomial in sp.cancel(det).as_numer_denom():
            assert len(sp.Poly(polynomial, c, b, r, z, eta).terms()) == 1
        minors[str(split)] = {'rows': rows, 'columns': columns, 'determinant': str(det)}
    report = {'status': 'PASS', 'scope': 'Finite certificates supporting the written exact paired (2,2) wall theorem, not global AS4 coverage.',
              'coefficient_ring': 'Q[a^+-1,b^+-1,u0,...,u5,d,e,p,q]; regular chart additionally inverts c,r,z,eta.',
              'sign_cases': reports, 'deformation_PBW': overlaps, 'all_three_relation_memberships': 'zero',
              'deformation_flattening_minors': minors,
              'minor_note': 'Sample only selects indices; displayed Laurent monomial determinants hold for every chart parameter.',
              'remaining': 'Separate-reader audit, novelty, further resonances and global coverage.'}
    path = Path(__file__).resolve().parents[1]/'certificates/resonance22_certificate.json'
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: RES22 both signs, four boundaries, PBW/Frobenius chart and eightfold relabeling')


if __name__ == '__main__':
    main()
