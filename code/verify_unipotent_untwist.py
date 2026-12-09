#!/usr/bin/env python3
"""Exact invariant quartics and all principal-Jordan scalar exclusions.

The Zhang-equivalence and PBW sufficiency arguments are in the proof text.
This checks their finite tensor inputs over Q and Q(i), not random samples.
"""
import itertools
import json
from pathlib import Path

import sympy as s

WORDS = list(itertools.product(range(4), repeat=4))
INDEX = {w: i for i, w in enumerate(WORDS)}
MARKERS = {
    '1': '0001 0011 0021 0031 0020 0111 0202 0211 0113 0213 1112 0033'.split(),
    '-1': '0000 0011 0021 0101 0111 0121 0202 0211 0023 1111 1122 1212'.split(),
    'i': '0001 0011 0021 0102 0111 0121 0211 0221 0311 1112'.split(),
}
MARKERS['-i'] = MARKERS['i']


def jordan(partition):
    N = s.zeros(4)
    offset = 0
    for size in partition:
        for j in range(size - 1):
            N[offset + j, offset + j + 1] = 1
        offset += size
    return N


def total_action(N):
    T = s.zeros(256)
    for col, word in enumerate(WORDS):
        for place in range(4):
            for j in range(4):
                if N[j, word[place]]:
                    out = list(word)
                    out[place] = j
                    T[INDEX[tuple(out)], col] += N[j, word[place]]
    return T


def cyclic_basis(lam):
    seen, columns = set(), []
    for word in WORDS:
        if word in seen:
            continue
        orbit, w = [], word
        while w not in orbit:
            orbit.append(w)
            seen.add(w)
            w = w[-1:] + w[:-1]
        if s.expand((-lam) ** len(orbit)) != 1:
            continue
        col = s.zeros(256, 1)
        for j, w in enumerate(orbit):
            col[INDEX[w]] = (-lam) ** j
        columns.append(col)
    return s.Matrix.hstack(*columns)


def invariant_basis(partition, lam):
    C = cyclic_basis(lam)
    K = (total_action(jordan(partition)) * C).nullspace()
    return C * s.Matrix.hstack(*K)


def flatten(B, coefficients):
    return s.Matrix(16, 16, list(B * s.Matrix(coefficients)))


def peel_squares(F, coefficients):
    """Every row/column supported only at 00 forces its coefficient to zero."""
    history = []
    for _ in range(len(coefficients) + 1):
        equations = []
        for i in range(16):
            if F[i, 0] != 0 and all(F[i, j] == 0 for j in range(1, 16)):
                equations.append(F[i, 0])
            if F[0, i] != 0 and all(F[j, i] == 0 for j in range(1, 16)):
                equations.append(F[0, i])
        if not equations:
            return F, history
        solutions = s.solve(equations, sorted(coefficients, key=str), dict=True)
        assert len(solutions) == 1
        sub = solutions[0]
        history.append({str(k): str(v) for k, v in sub.items()})
        F = F.subs(sub).applyfunc(s.expand)
    raise AssertionError('square peeling did not terminate')


def no_high_mixed_terms(F):
    assert all(F[:, j] == s.zeros(16, 1) for j in (11, 14, 15))


def main():
    partitions = [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    scalars = [('1', s.S.One), ('-1', -s.S.One), ('i', s.I), ('-i', -s.I)]
    expected = [[12, 12, 10, 10], [18, 20, 16, 16], [26, 26, 22, 22],
                [32, 34, 30, 30], [66, 70, 60, 60]]
    dimensions, bases, sparse = [], {}, {}
    for partition, dims in zip(partitions, expected):
        row = []
        for (label, lam), dim in zip(scalars, dims):
            B = invariant_basis(partition, lam)
            assert B.cols == dim
            row.append(B.cols)
            if partition == (4,):
                marker_rows = [INDEX[tuple(map(int, word))] for word in MARKERS[label]]
                assert B[marker_rows, :] == s.eye(dim)
                assert (total_action(jordan(partition)) * B).applyfunc(s.expand) == s.zeros(256, dim)
                # Directly check the right-cyclic equation, including signs.
                for i, word in enumerate(WORDS):
                    source = word[1:] + word[:1]
                    assert (lam * B[INDEX[source], :] + B[i, :]).applyfunc(s.expand) == s.zeros(1, dim)
                bases[label] = B
                sparse[label] = [{''.join(map(str, w)): str(B[i, j])
                                  for i, w in enumerate(WORDS) if B[i, j] != 0}
                                 for j in range(dim)]
        dimensions.append({'partition': list(partition), 'dimensions': row})

    c = s.symbols('c0:12')
    exclusions = {}
    for label, sign in [('i', 1), ('-i', -1)]:
        F = flatten(bases[label], c[:10])
        remainder, steps = peel_squares(F, c[:10])
        wanted = {c[7]: -2 * (1 + sign * s.I) * c[9], c[8]: 3 * c[9]}
        assert remainder == F.subs(wanted).applyfunc(s.expand)
        no_high_mixed_terms(remainder)
        exclusions[label] = steps

    F = flatten(bases['-1'], c)
    first, steps = peel_squares(F, c)
    assert first == F.subs(c[10], -s.Rational(4, 5) * c[11])
    weights = [i // 4 + i % 4 for i in range(16)]
    assert all(first[i, j] == 0 for i in range(16) for j in range(16)
               if weights[i] + weights[j] > 6)
    indices = [1, 2, 3, 5, 6, 7, 9, 10, 11]
    assert 2 * sum(weights[i] for i in indices) == 54
    top = s.Matrix(16, 16, lambda i, j: first[i, j]
                   if weights[i] + weights[j] == 6 else 0)
    minor = s.factor(top[indices, indices].det())
    assert minor == -s.Rational(729, 781250) * c[11] ** 9
    remainder, more = peel_squares(first.subs(c[11], 0), c)
    wanted = {c[10]: 0, c[11]: 0, c[8]: 0, c[5]: c[9],
              c[6]: 2 * c[9], c[7]: -c[9], c[4]: 0}
    assert remainder == F.subs(wanted, simultaneous=True).applyfunc(s.expand)
    no_high_mixed_terms(remainder)
    exclusions['-1'] = {'square_steps': steps + more, 'rank_minor': str(minor),
                         'indices': indices, 'minor_weight': 54}

    F = flatten(bases['1'], c)
    first, steps = peel_squares(F, c)
    assert first == F.subs(c[11], 0)
    remainder, more = peel_squares(first.subs(c[9], 0), c)
    assert remainder == F.subs({c[11]: 0, c[9]: 0,
                                c[10]: -s.Rational(5, 3) * c[8]}).applyfunc(s.expand)
    no_high_mixed_terms(remainder)
    # The complete top weight is precisely the volume tensor; this supplies
    # every commutator leading term, not just a sample rank calculation.
    top_vector = s.zeros(256, 1)
    for word in itertools.permutations(range(4)):
        inversions = sum(word[i] > word[j] for i in range(4) for j in range(i+1, 4))
        top_vector[INDEX[word]] = -c[9] * (-1) ** inversions
    actual = s.Matrix([first[i // 16, i % 16] if sum(w) >= 6 else 0
                       for i, w in enumerate(WORDS)])
    assert actual == top_vector
    # The leading six-commutator and four-syzygy spaces have the stated ranks.
    volume = top_vector.subs(c[9], 1)
    assert s.Matrix(16, 16, list(volume)).rank() == 6
    assert s.Matrix(4, 64, list(volume)).rank() == 4
    assert s.Matrix(64, 4, list(volume)).rank() == 4
    exclusions['1'] = {'square_steps': steps, 'if_c9_zero': more,
                       'top_term': '-c9 * alternating(0123)', 'leading_ranks': [4, 6, 4]}

    result = {'status': 'PASS', 'scalar_order': ['1', '-1', 'i', '-i'],
              'candidate_dimensions': dimensions, 'coordinate_words': MARKERS,
              'principal_bases': sparse, 'principal_exclusions': exclusions,
              'scope': 'all linear invariant quartics and finite principal-Jordan exclusion/PBW inputs',
              'limitations': 'Untwisting, growth, and PBW/Frobenius implications are proved in text; independent audit pending.'}
    out = Path(__file__).resolve().parents[1] / 'certificates/unipotent_untwist_certificate.json'
    out.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print('PASS: all five Jordan candidate spaces; principal scalar exclusions and PBW leading tensors')


if __name__ == '__main__':
    main()
