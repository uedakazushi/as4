"""Finite exact certificates for the minimal repeated-eigenvalue Jordan stratum.

The untwisting argument, exhaustive rank splitting and growth arguments are
written in research/proofs/JORDAN211.tex. No generic-point calculation is
used to discard special h,j values. Separate-reader audit remains pending.
"""
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from verify_resonance22 import tensor, WORDS, INDEX


def main():
    a, b, d = sp.symbols('a b d', nonzero=True)
    h, j = sp.symbols('h j')
    A, B, C, D, E, F = sp.symbols('A B C D E F')
    la = (a, a, b, 1/(a*a*b))
    reps, coefficients = [], []
    for pattern, pair in enumerate(((A, B), (C, D), (E, F))):
        for i, k in product(range(2), repeat=2):
            reps.append(((2, i, k, 3), (2, i, 3, k), (2, 3, i, k))[pattern])
            coefficients.append({(0, 0): pair[0], (0, 1): pair[1],
                                 (1, 0): -pair[1], (1, 1): 0}[i, k])
    w0 = tensor(la, reps, coefficients)
    total_n = sp.zeros(256, 1)
    w = sp.zeros(256, 1)
    for word, value in zip(WORDS, w0):
        w[INDEX[word]] += value
        assert word.count(1) <= 1 or value == 0
        for slot in range(4):
            if word[slot] == 1:
                changed = word[:slot]+(0,)+word[slot+1:]
                total_n[INDEX[changed]] += value
                w[INDEX[changed]] -= sp.Rational(slot, 4)*value
    assert total_n.applyfunc(sp.factor) == sp.zeros(256, 1)
    w = w.applyfunc(sp.factor)
    nu = sp.diag(*la)
    nu[0, 1] = a
    cyclic = sp.zeros(256, 1)
    for word, value in zip(WORDS, w):
        rotated = word[-1:]+word[:-1]
        for i in range(4):
            cyclic[INDEX[(i,)+rotated[1:]]] += nu[i, rotated[0]]*value
    assert (cyclic+w).applyfunc(sp.factor) == sp.zeros(256, 1)
    matrix = sp.Matrix(16, 16, list(w))
    assert (matrix-sp.kronecker_product(nu, nu)*matrix.T).applyfunc(sp.factor) == sp.zeros(16)
    groups = [([11, 14], [0, 1, 4, 5]), ([0, 1, 4, 5], [11, 14]),
              ([3, 7, 12, 13], [2, 6, 8, 9]), ([2, 6, 8, 9], [3, 7, 12, 13])]
    covered = {(rr, cc) for rows, columns in groups for rr in rows for cc in columns}
    assert all(matrix[rr, cc] == 0 for rr in range(16) for cc in range(16) if (rr, cc) not in covered)
    blocks = [matrix[rr, cc] for rr, cc in groups]
    assert blocks[1] == a*a*blocks[0].T
    for columns in combinations(range(4), 2):
        minor = sp.factor(blocks[0][:, list(columns)].det())
        assert minor == 0 or sp.factor(minor/(A*F-B*E)) in (1/(a*a*b), -1/(a*a*b))
    assert sp.factor(blocks[2].det()-(B*F-D*D)**2/(a*a*b**4)) == 0
    rational_chart = {F: D*D/B, E: A*D*D/(B*B)}
    for block in blocks[2:]:
        for rr in combinations(range(4), 3):
            for cc in combinations(range(4), 3):
                assert sp.factor(block[list(rr), list(cc)].det().subs(rational_chart)) == 0
    boundaries = []
    for name, sub, forbidden, free in [
        ('B nonzero, F=0', {F: 0, D: 0, E: 0}, {(2, 1), (1, 3), (3, 2)}, [(1, 1, 2, 3), (1, 2, 2, 3)]),
        ('B=0, F nonzero', {B: 0, D: 0, A: 0}, {(1, 2), (3, 1), (2, 3)}, [(1, 1, 3, 2), (1, 3, 3, 2)])]:
        face = matrix.subs(sub)
        for row in range(16):
            for column, word in enumerate(product(range(4), repeat=2)):
                if 0 not in word and word not in forbidden:
                    assert face[row, column] == 0
        for left, right in product(free, repeat=2):
            word = left+right
            assert all(word[slot:slot+2] not in forbidden for slot in range(7))
        boundaries.append({'face': name, 'kill': 'x1', 'forbidden_pairs': sorted(forbidden),
                           'free_degree_four_words': free})
    face = matrix.subs({B: 0, F: 0, D: 0})
    for row in range(16):
        for column, word in enumerate(product(range(4), repeat=2)):
            if set(word) <= {0, 1} and word != (0, 0):
                assert face[row, column] == 0

    chart = {A: h, B: 1, C: j, D: d, E: h*d*d, F: d*d}
    wc = w.subs(chart)
    kappa = h-sp.Rational(1, 4)
    ell_y, ell_z = h+j/d+sp.Rational(1, 4), h-j/d+sp.Rational(1, 4)
    rules = {(1, 0): {(0, 1): 1, (0, 0): kappa},
             (2, 0): {(0, 2): -a*d},
             (2, 1): {(1, 2): -a*d, (0, 2): -a*d*ell_y},
             (3, 0): {(0, 3): -1/d},
             (3, 1): {(1, 3): -1/d, (0, 3): -ell_z/d},
             (3, 2): {(2, 3): a*a*b*d*d}}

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
    for i, k, l in combinations(range(4), 3):
        source, difference = (l, k, i), {}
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
    for split, rank in ((1, 4), (2, 6), (3, 4)):
        flatten = sp.Matrix(4**split, 4**(4-split), list(wc))
        # Deliberately select at h=1/4: do not lose the commutative U-plane case.
        sample = {a: 2, b: 3, d: 5, h: sp.Rational(1, 4), j: 0}
        rows = list(flatten.subs(sample).T.rref()[1])
        columns = list(flatten[rows, :].subs(sample).rref()[1])
        assert len(rows) == len(columns) == rank
        det = sp.factor(flatten[rows, columns].det())
        for polynomial in sp.cancel(det).as_numer_denom():
            assert len(sp.Poly(polynomial, a, b, d, h, j).terms()) == 1
        minors[str(split)] = {'rows': rows, 'columns': columns, 'determinant': str(det)}

    perm = (0, 1, 3, 2)
    action = {b: 1/(a*a*b), d: 1/(a*d), j: -j/(a*d*d)}
    swapped = sp.Matrix([wc[INDEX[tuple(perm[i] for i in word)]] for word in WORDS])
    assert (swapped+d*d/b*wc.subs(action, simultaneous=True)).applyfunc(sp.factor) == sp.zeros(256, 1)
    # Symbolic centralizer maps preserve every relation, including h=1/4.
    s, sy, sz = sp.symbols('s sy sz', nonzero=True)
    t = sp.symbols('t')
    images = [{0: s}, {0: s*t, 1: s}, {2: sy}, {3: sz}]
    for pair, rhs in rules.items():
        relation = {pair: sp.Integer(1)}
        for word, coefficient in rhs.items():
            relation[word] = relation.get(word, 0)-coefficient
        reduced = {}
        for word, coefficient in relation.items():
            for i, ci in images[word[0]].items():
                for k, ck in images[word[1]].items():
                    for term, value in normal((i, k)).items():
                        reduced[term] = reduced.get(term, 0)+coefficient*ci*ck*value
        assert all(sp.factor(value) == 0 for value in reduced.values())
    sample = [sp.Rational(2), sp.Rational(2), sp.Rational(3), sp.Rational(1, 12)]
    resonances = [alpha for alpha in product(range(5), repeat=4) if sum(alpha) == 4
                  and sp.prod(value**n for value, n in zip(sample, alpha)) == 1]
    assert set(resonances) == {(2, 0, 1, 1), (1, 1, 1, 1), (0, 2, 1, 1)}
    report = {'status': 'PASS', 'scope': 'Finite identities for the exact 2011/1111/0211 resonance stratum with a nontrivial 2x2 Jordan block only.',
              'ring': 'Q[a^+-1,b^+-1,A,B,C,D,E,F]; regular chart Q[a^+-1,b^+-1,d^+-1,h,j].',
              'candidate_dimension': 6, 'cyclic_equation': 'verified for all six coefficients',
              'blocks': [{'rows': rr, 'columns': cc, 'matrix': [[str(v) for v in block.row(i)] for i in range(block.rows)]}
                         for (rr, cc), block in zip(groups, blocks)],
              'rank_equations': ['A*F=B*E', 'B*F=D^2'], 'nonzero_chart': {str(k): str(v) for k, v in chart.items()},
              'boundary_quotients': boundaries, 'both_B_F_zero': 'U quotient has at most x1^2 relation; exponential growth',
              'PBW_overlaps': overlaps, 'all_three_relation_memberships': 'zero', 'flattening_minors': minors,
              'minor_note': 'Sample h=1/4 chooses indices only; displayed Laurent monomials prove all h,j.',
              'swap': '(a,b,h,j,d)->(a,1/(a^2*b),h,-j/(a*d^2),1/(a*d))', 'swap_tensor_scalar': '-d^2/b',
              'centralizer_sufficiency': 'all six relations preserved symbolically',
              'exact_spectral_example': {'eigenvalues': list(map(str, sample)), 'resonances': resonances},
              'remaining': 'Separate-reader audit, novelty, semisimple repeated stratum and global coverage.'}
    out = Path(__file__).resolve().parents[1]/'certificates/jordan211_certificate.json'
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: JORDAN211 candidate, ranks, growth boundaries, all-parameter PBW/Frobenius and isomorphism maps')


if __name__ == '__main__':
    main()
