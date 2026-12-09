"""Finite certificates for the exact semisimple repeated-eigenvalue stratum.

The exhaustive growth and Frobenius relative-order arguments, and the GL2
orbit classification, are written in research/proofs/SEMISIMPLE211.tex.
Symbolic PBW/Frobenius checks cover every canonical family, including its
special coefficients; they do not prove global AS4 coverage.
"""
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from verify_resonance22 import tensor, WORDS, INDEX


def make_tensor(a, b, A, C, E):
    reps, coefficients = [], []
    for pattern, matrix in enumerate((A, C, E)):
        for i, j in product(range(2), repeat=2):
            reps.append(((2, i, j, 3), (2, i, 3, j), (2, 3, i, j))[pattern])
            coefficients.append(matrix[i, j])
    return tensor((a, a, b, 1/(a*a*b)), reps, coefficients)


def main():
    a, b, v, gamma = sp.symbols('a b v gamma', nonzero=True)
    AA = sp.Matrix(2, 2, sp.symbols('A0:4'))
    CC = sp.Matrix(2, 2, sp.symbols('C0:4'))
    EE = sp.Matrix(2, 2, sp.symbols('E0:4'))
    general = make_tensor(a, b, AA, CC, EE)
    flatten = sp.Matrix(16, 16, list(general))
    groups = [([11, 14], [0, 1, 4, 5]), ([0, 1, 4, 5], [11, 14]),
              ([3, 7, 12, 13], [2, 6, 8, 9]), ([2, 6, 8, 9], [3, 7, 12, 13])]
    blocks = [flatten[rr, cc] for rr, cc in groups]
    expected = ((-CC).row_join(AA.T/a).col_join((-EE).row_join(CC.T/a)))/b
    assert (blocks[2]-expected).applyfunc(sp.factor) == sp.zeros(4)
    assert (blocks[1]-a*a*blocks[0].T).applyfunc(sp.factor) == sp.zeros(4, 2)
    assert (blocks[3]-a*b*blocks[2].T).applyfunc(sp.factor) == sp.zeros(4)
    covered = {(i, j) for rr, cc in groups for i in rr for j in cc}
    assert all(flatten[i, j] == 0 for i in range(16) for j in range(16) if (i, j) not in covered)

    def quotient_check(matrix, killed, forbidden, free):
        for row in range(16):
            for column, word in enumerate(product(range(4), repeat=2)):
                if not any(i in killed for i in word) and word not in forbidden:
                    assert sp.factor(matrix[row, column]) == 0
        for left, right in product(free, repeat=2):
            word = left+right
            assert all(word[i:i+2] not in forbidden for i in range(len(word)-1))
        return {'killed': sorted(killed), 'forbidden': sorted(forbidden), 'freely_concatenable_words': free}

    # Canonical rank (s,t)=(2,1) after the rank-one factorization in the proof.
    ar = sp.Matrix([[-1/gamma, 0], [0, 0]])
    er = sp.Matrix([[0, 0], [0, -gamma]])
    cr = sp.Matrix([[0, -1], [0, 0]])
    wr = make_tensor(a, b, ar, cr, er)
    mr = sp.Matrix(16, 16, list(wr))
    assert mr[groups[2][0], groups[2][1]].rank() == 1
    boundaries = [quotient_check(mr, set(), {(0, 0), (1, 1), (2, 3), (3, 2),
                    (1, 2), (2, 0), (0, 3), (3, 1)}, [(0, 2, 2, 1, 3), (0, 2, 1, 3, 3)])]
    p, q, r, t = sp.symbols('p q r t')
    ar = sp.Matrix([[0, 1], [0, 0]])
    cr = sp.Matrix([[p, q], [r, t]])
    mm = (-cr).row_join(ar.T).col_join((-v*ar).row_join(cr.T))
    minors = [sp.factor(mm[list(rr), list(cc)].det())
              for rr in combinations(range(4), 3) for cc in combinations(range(4), 3)]
    actual = sp.groebner(minors, p, q, r, t, domain=sp.QQ.frac_field(v))
    expected_ideal = sp.groebner([p, t, q*r], p, q, r, t, domain=sp.QQ.frac_field(v))
    assert actual == expected_ideal
    # Explicit minors give the same result with only the unit v cancelled.
    for wanted in (p*t, q*r, p*(p*t-q*r-v), t*(p*t-q*r-v)):
        assert any(sp.factor(f-wanted) == 0 or sp.factor(f+wanted) == 0 for f in minors)
    for name, cr, killed, forbidden, free in [
        ('r=0', sp.Matrix([[0, q], [0, 0]]), {3}, {(0, 1), (1, 2), (2, 0)}, [(0, 0, 2, 1), (0, 2, 2, 1)]),
        ('q=0', sp.Matrix([[0, 0], [r, 0]]), {2}, {(0, 1), (1, 3), (3, 0)}, [(0, 0, 3, 1), (0, 3, 3, 1)])]:
        wm = make_tensor(a, b, ar, cr, v*ar)
        rec = quotient_check(sp.Matrix(16, 16, list(wm)), killed, forbidden, free)
        rec['face'] = name
        boundaries.append(rec)

    alpha, m, n, delta, s = sp.symbols('alpha m n delta s', nonzero=True)
    u = sp.symbols('u')
    families = [
        ('quantum_diagonal', sp.Matrix([[0, 1], [-alpha, 0]]), sp.diag(m, n), m*n),
        ('commutative_Jordan_action', sp.Matrix([[0, 1], [-1, 0]]), sp.Matrix([[m, 1], [0, m]]), m*m),
        ('symmetric_antidiagonal_action', sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, 1], [delta, 0]]), delta),
        ('Jordan_plane', sp.Matrix([[-1, -1], [1, 0]]), sp.Matrix([[s, 0], [s*u, s]]), s*s)]
    charts = []
    for name, Q, M, kappa in families:
        assert (M.T*Q*M-kappa*Q).applyfunc(sp.factor) == sp.zeros(2)
        K = Q.T.inv()*Q
        L = (-a*M.inv()*K).applyfunc(sp.factor)
        assert (M*K-K*M).applyfunc(sp.factor) == sp.zeros(2)
        assert (K.T*Q*K-Q).applyfunc(sp.factor) == sp.zeros(2)
        assert (L.T*Q*L-a*a/kappa*Q).applyfunc(sp.factor) == sp.zeros(2)
        C, E = Q.T*M/a, kappa*Q/(a*a)
        wc = make_tensor(a, b, Q, C, E)
        rules = {(1, 0): {(i, j): -Q[i, j]/Q[1, 0] for i, j in product(range(2), repeat=2)
                          if (i, j) != (1, 0) and Q[i, j] != 0},
                 (3, 2): {(2, 3): b*kappa}}
        for i in range(2):
            rules[2, i] = {(j, 2): M[i, j] for j in range(2) if M[i, j] != 0}
            rules[3, i] = {(j, 3): L[i, j] for j in range(2) if L[i, j] != 0}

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
        for slot in range(3):
            reduced = {}
            for word, coefficient in zip(WORDS, wc):
                pair = word[slot:slot+2]
                for replacement, value in rules.get(pair, {pair: 1}).items():
                    term = word[:slot]+replacement+word[slot+2:]
                    reduced[term] = reduced.get(term, 0)+coefficient*value
            assert all(sp.factor(value) == 0 for value in reduced.values())
        determinant_report = {}
        for split, rank in ((1, 4), (2, 6), (3, 4)):
            mat = sp.Matrix(4**split, 4**(4-split), list(wc))
            sample = {a: 2, b: 3, alpha: 1, m: 2, n: 2, delta: 4, s: 2, u: 0}
            rows = list(mat.subs(sample).T.rref()[1])
            columns = list(mat[rows, :].subs(sample).rref()[1])
            assert len(rows) == len(columns) == rank
            det = sp.factor(mat[rows, columns].det())
            for polynomial in sp.cancel(det).as_numer_denom():
                assert len(sp.Poly(polynomial, a, b, alpha, m, n, delta, s, u).terms()) == 1, (name, split, det)
            determinant_report[str(split)] = {'rows': rows, 'columns': columns, 'determinant': str(det)}
        perm = (0, 1, 3, 2)
        swapped = sp.Matrix([wc[INDEX[tuple(perm[i] for i in word)]] for word in WORDS])
        target = make_tensor(a, 1/(a*a*b), Q, Q.T*L/a, Q/kappa)
        assert (swapped+kappa/(a*a*b)*target).applyfunc(sp.factor) == sp.zeros(256, 1)
        charts.append({'name': name, 'Q': str(Q), 'M': str(M), 'kappa': str(kappa), 'L': str(L),
                       'PBW': 'four zero overlaps', 'memberships': 'all three zero',
                       'flattening_minors': determinant_report, 'swap_tensor_scalar': str(-kappa/(a*a*b))})
    report = {'status': 'PASS', 'scope': 'Finite identities for the semisimple part of the exact 2011/1111/0211 stratum; not global AS4 coverage.',
              'general_candidate_dimension': 12,
              'blocks': [{'rows': rr, 'columns': cc, 'matrix': [[str(v) for v in block.row(i)] for i in range(block.rows)]}
                         for (rr, cc), block in zip(groups, blocks)],
              'growth_boundaries': boundaries, 'rank_one_A_minors': list(map(str, minors)),
              'rank_one_A_ideal': ['p', 't', 'q*r'], 'only_unit_in_boundary_elimination': 'v',
              'regular_canonical_charts': charts,
              'minor_note': 'Samples choose indices only. Laurent monomial determinants cover all chart values, including scalar actions and u=0.',
              'written_proof_obligations': ['s=2 rank-one factorization', 'A/E nonzero by Frobenius relative order', 'all GL2 normal forms and centralizers'],
              'remaining': 'Separate-reader audit, novelty and all additional-resonance strata.'}
    out = Path(__file__).resolve().parents[1]/'certificates/semisimple211_certificate.json'
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: SEMISIMPLE211 blocks, three growth boundaries, four canonical regular charts and spectral swap')


if __name__ == '__main__':
    main()
