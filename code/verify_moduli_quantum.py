#!/usr/bin/env python3
"""Exact degree-three tangent certificate for the generic quantum AS4 component.

Convention: x_i x_j = q_ij x_j x_i for i < j; indices are 0,...,3.
This verifies one rational point, not all AS4 components or AS regularity.
The proof of AS regularity uses the ordinary skew-polynomial PBW presentation.
No external assets or nonstandard Python packages are required.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
import json


N = 4
PAIRS = list(combinations(range(N), 2))
TRIPLES = list(combinations(range(N), 3))
Q = dict(zip(PAIRS, map(F, (2, 3, 5, 7, 11, 13))))
MON2 = list(combinations_with_replacement(range(N), 2))
MON3 = list(combinations_with_replacement(range(N), 3))
WORDS3 = list(product(range(N), repeat=3))
IDX3 = {m: i for i, m in enumerate(MON3)}
WORDIDX3 = {w: i for i, w in enumerate(WORDS3)}
COCHAINS = [(ij, m) for ij in PAIRS for m in MON2]


def reduced(word):
    """The PBW coefficient and increasing word, using exact rational scalars."""
    c = F(1)
    for i in range(len(word)):
        for j in range(i + 1, len(word)):
            if word[i] > word[j]:
                c /= Q[word[j], word[i]]
    return c, tuple(sorted(word))


def rank_pivots(matrix):
    """Exact row echelon rank and original-row/column indices of a rank minor."""
    a = [list(map(F, row)) for row in matrix]
    row_ids = list(range(len(a)))
    rank = 0
    rows, cols = [], []
    for col in range(len(a[0]) if a else 0):
        pivot = next((r for r in range(rank, len(a)) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        row_ids[rank], row_ids[pivot] = row_ids[pivot], row_ids[rank]
        rows.append(row_ids[rank])
        cols.append(col)
        pv = a[rank][col]
        for r in range(rank + 1, len(a)):
            if a[r][col]:
                factor = a[r][col] / pv
                for c in range(col, len(a[r])):
                    a[r][c] -= factor * a[rank][c]
        rank += 1
        if rank == len(a):
            break
    return rank, rows, cols


def determinant(matrix):
    a = [list(map(F, row)) for row in matrix]
    n = len(a)
    det = F(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if a[r][col]), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det = -det
        pv = a[col][col]
        det *= pv
        for r in range(col + 1, n):
            if a[r][col]:
                factor = a[r][col] / pv
                for c in range(col, n):
                    a[r][c] -= factor * a[col][c]
    return det


def mul_matrix(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
            for row in a]


def weight(output, inputs):
    return tuple(output.count(i) - inputs.count(i) for i in range(N))


def main():
    # M:(R tensor V) direct sum (V tensor R) -> V tensor 3.
    source = [('right', ij, a) for ij in PAIRS for a in range(N)]
    source += [('left', ij, a) for ij in PAIRS for a in range(N)]
    source_idx = {s: i for i, s in enumerate(source)}
    M = [[F(0) for _ in source] for _ in WORDS3]
    for col, (side, (i, j), a) in enumerate(source):
        for word2, c in [((i, j), F(1)), ((j, i), -Q[i, j])]:
            word = word2 + (a,) if side == 'right' else (a,) + word2
            M[WORDIDX3[word]][col] += c

    # Four explicit quantum alternating tensors give all kernel syzygies.
    K = [[F(0) for _ in TRIPLES] for _ in source]
    terms = []
    for col, (i, j, k) in enumerate(TRIPLES):
        ts = [('right', (i, j), k, F(1)),
              ('right', (i, k), j, -Q[j, k]),
              ('right', (j, k), i, Q[i, j] * Q[i, k]),
              ('left', (j, k), i, -F(1)),
              ('left', (i, k), j, Q[i, j]),
              ('left', (i, j), k, -Q[j, k] * Q[i, k])]
        terms.append(ts)
        for side, ij, a, c in ts:
            K[source_idx[side, ij, a]][col] += c
    assert all(x == 0 for row in mul_matrix(M, K) for x in row)
    assert rank_pivots(M)[0] == 44
    assert rank_pivots(K)[0] == 4

    # Tangent space to rank(M)<=44: ker Theta, Theta:Hom(R,A_2)->Hom(K,A_3).
    Theta = [[F(0) for _ in COCHAINS] for _ in range(len(TRIPLES) * len(MON3))]
    for col, (ij, mon) in enumerate(COCHAINS):
        for ti, ts in enumerate(terms):
            for side, term_ij, a, c in ts:
                if ij != term_ij:
                    continue
                word = mon + (a,) if side == 'right' else (a,) + mon
                coeff, out = reduced(word)
                Theta[ti * len(MON3) + IDX3[out]][col] += c * coeff

    # The infinitesimal GL4 action r -> (X tensor 1+1 tensor X)r modulo R.
    Orbit = [[F(0) for _ in range(N * N)] for _ in COCHAINS]
    cochain_idx = {c: i for i, c in enumerate(COCHAINS)}
    for a in range(N):
        for b in range(N):
            col = N * a + b  # X sends x_b to x_a.
            for (i, j), q in Q.items():
                raw = []
                if i == b:
                    raw += [((a, j), F(1)), ((j, a), -q)]
                if j == b:
                    raw += [((i, a), F(1)), ((a, i), -q)]
                for word, c in raw:
                    coeff, out = reduced(word)
                    Orbit[cochain_idx[((i, j), out)]][col] += c * coeff

    # Derivatives of the six parameters, dr_ij/dq_ij = -x_j x_i.
    Param = [[F(0) for _ in PAIRS] for _ in COCHAINS]
    for col, ij in enumerate(PAIRS):
        i, j = ij
        coeff, out = reduced((j, i))
        Param[cochain_idx[ij, out]][col] = -coeff
    Both = [a + b for a, b in zip(Orbit, Param)]
    assert all(x == 0 for row in mul_matrix(Theta, Both) for x in row)
    orbit_rank, _, _ = rank_pivots(Orbit)
    param_rank, _, _ = rank_pivots(Param)
    family_rank, _, _ = rank_pivots(Both)
    theta_rank, pivot_rows, pivot_cols = rank_pivots(Theta)
    minor = [[Theta[r][c] for c in pivot_cols] for r in pivot_rows]
    minor_det = determinant(minor)
    assert (orbit_rank, param_rank, family_rank, theta_rank) == (12, 6, 18, 42)
    assert minor_det != 0
    assert 60 - theta_rank == family_rank
    # Decompose the same certificate by diagonal-torus characters. This gives
    # twelve 3x3 blocks of rank 2, eighteen 2x1 blocks of rank 1, and a zero
    # 4x6 block. Four additional rows have no matching source character.
    column_weights = [weight(mon, ij) for ij, mon in COCHAINS]
    row_weights = [weight(mon, ijk) for ijk in TRIPLES for mon in MON3]
    assert all(Theta[r][c] == 0
               for r, wr in enumerate(row_weights)
               for c, wc in enumerate(column_weights) if wr != wc)
    blocks = []
    for w in sorted(set(column_weights)):
        rows = [r for r, wr in enumerate(row_weights) if wr == w]
        cols = [c for c, wc in enumerate(column_weights) if wc == w]
        block = [[Theta[r][c] for c in cols] for r in rows]
        brank, prows, pcols = rank_pivots(block)
        bminor = [[block[r][c] for c in pcols] for r in prows]
        bdet = determinant(bminor) if brank else F(1)
        blocks.append({'weight': w, 'shape': [len(rows), len(cols)],
                       'rank': brank,
                       'minor_rows_in_block': prows,
                       'minor_columns_in_block': pcols,
                       'minor_determinant': str(bdet),
                       'matrix': [[str(a) for a in row] for row in block]})
    assert sum(b['rank'] for b in blocks) == 42
    assert sum(b['shape'] == [3, 3] and b['rank'] == 2 for b in blocks) == 12
    assert sum(b['shape'] == [2, 1] and b['rank'] == 1 for b in blocks) == 18
    assert sum(b['shape'] == [4, 6] and b['rank'] == 0 for b in blocks) == 1
    print(json.dumps({
        'status': 'PASS',
        'scope': 'one rational quantum point; exact tangent/component certificate',
        'q_01_q_02_q_03_q_12_q_13_q_23': [str(Q[p]) for p in PAIRS],
        'degree3_relation_map_shape': [64, 48],
        'degree3_relation_map_rank': 44,
        'degree3_syzygy_dimension': 4,
        'Theta_shape': [80, 60],
        'Theta_rank': theta_rank,
        'tangent_dimension': 60 - theta_rank,
        'orbit_tangent_rank': orbit_rank,
        'parameter_tangent_rank': param_rank,
        'combined_tangent_rank': family_rank,
        'generic_stabilizer_dimension': 16 - orbit_rank,
        'generic_rational_quotient_dimension': family_rank - orbit_rank,
        'quotient_stack_dimension': family_rank - 16,
        'rank_minor_rows_zero_based': pivot_rows,
        'rank_minor_columns_zero_based': pivot_cols,
        'rank_minor_determinant': str(minor_det),
        'weight_blocks': blocks,
        'formal_proof_checked': False,
        'all_AS4_components_determined': False,
    }, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
