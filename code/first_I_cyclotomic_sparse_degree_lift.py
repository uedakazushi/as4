#!/usr/bin/env python3
"""Bounded sparse constant-field elimination followed by exact Dixon solve.

This is a discovery program. Only the final fresh polynomial-source replay
turns the output into positive source identities.
"""
import argparse
import heapq
import json
import math
from pathlib import Path
import time

from flint import fmpq, fmpq_mat, fmpz_poly, nmod_mat
from first_I_cyclotomic_field import CF
from first_I_cyclotomic_localized_source import data
from first_I_cyclotomic_closed_point_lift import pivots
from verify_first_I_cyclotomic_integral import replay

Z = (fmpq(0), fmpq(0))


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def mul(a, b):
    vv = a[1]*b[1]
    return a[0]*b[0]-vv, a[0]*b[1]+a[1]*b[0]-vv


def inverse(a):
    norm = a[0]*a[0]-a[0]*a[1]+a[1]*a[1]
    assert norm
    return (a[0]-a[1])/norm, -a[1]/norm


def solve(rows, nc, nt, prebudget=300, maxfill=16384, dense_cap=12000, batch=64, symmetric=False,
          exporter=None):
    start = time.monotonic()
    prime, omega = 1009, 374
    def residue(q):
        assert int(q.denominator) % prime
        return int(q.numerator)*pow(int(q.denominator), -1, prime) % prime
    def value(c):
        return (residue(c[0])+omega*residue(c[1])) % prime
    def invertible_modp(c):
        u, v = residue(c[0]), residue(c[1])
        return (u*u-u*v+v*v) % prime != 0
    active = set(range(len(rows)))
    counts = [sum(j < nc for j in row) for row in rows]
    support = [set() for _ in range(nc)]
    heap, versions = [], [0]*len(rows)
    for i, row in enumerate(rows):
        heapq.heappush(heap, (counts[i], i, 0))
        for j in row:
            if j < nc:
                support[j].add(i)
    col_versions = [0]*nc
    col_heap = [(len(s), j, 0) for j, s in enumerate(support) if s]
    heapq.heapify(col_heap)
    history = []
    while heap and time.monotonic()-start < prebudget:
        candidates, pending = [], []
        while heap and len(pending) < batch:
            item = heapq.heappop(heap)
            count, i, version = item
            if i not in active or version != versions[i]:
                continue
            if count == 0:
                assert not any(rows[i].values()), ('exact inconsistent coefficient row', i)
                active.remove(i)
                continue
            pending.append(item)
            choices = sorted((j for j in rows[i] if j < nc), key=lambda j: len(support[j]))
            for j in choices:
                if invertible_modp(rows[i][j]):
                    candidates.append(((count-1)*(len(support[j])-1), i, j))
                    break
        col_pending = []
        if symmetric:
            while col_heap and len(col_pending) < batch:
                item = heapq.heappop(col_heap)
                count, j, version = item
                if version != col_versions[j] or not support[j]:
                    continue
                col_pending.append(item)
                for h in sorted(support[j], key=lambda h: counts[h]):
                    if invertible_modp(rows[h][j]):
                        candidates.append(((counts[h]-1)*(count-1), h, j))
                        break
        if not candidates:
            for item in pending:
                heapq.heappush(heap, item)
            for item in col_pending:
                heapq.heappush(col_heap, item)
            if pending:
                print('SPARSE_STOP_NO_GOOD_PIVOT', flush=True)
            break
        fill, i, j = min(candidates)
        for item in pending:
            if item[1] != i:
                heapq.heappush(heap, item)
        for item in col_pending:
            if item[1] != j:
                heapq.heappush(col_heap, item)
        count = counts[i]
        if fill > maxfill:
            print('SPARSE_FILL_GATE', fill, count, len(support[j]), flush=True)
            break
        inv = inverse(rows[i][j])
        normalized = {k: mul(c, inv) for k, c in rows[i].items() if k != j}
        changed_columns = {j}
        elimination_factors = []
        for h in list(support[j]):
            if h == i:
                continue
            row = rows[h]
            coefficient = row.pop(j)
            if exporter is not None:
                elimination_factors.append((h, coefficient))
            counts[h] -= 1
            for k, c in normalized.items():
                old = row.get(k, Z)
                new = sub(old, mul(coefficient, c))
                if new != Z:
                    row[k] = new
                    if k < nc and old == Z:
                        counts[h] += 1
                        support[k].add(h)
                        changed_columns.add(k)
                elif k in row:
                    del row[k]
                    if k < nc:
                        counts[h] -= 1
                        support[k].discard(h)
                        changed_columns.add(k)
            versions[h] += 1
            heapq.heappush(heap, (counts[h], h, versions[h]))
        for k in rows[i]:
            if k < nc:
                support[k].discard(i)
                changed_columns.add(k)
        support[j].clear()
        rows[i] = {}
        active.remove(i)
        if symmetric:
            for k in changed_columns:
                col_versions[k] += 1
                if support[k]:
                    heapq.heappush(col_heap, (len(support[k]), k, col_versions[k]))
        if exporter is not None:
            exporter.pivot(i, j, inv, normalized, elimination_factors)
        history.append((j, normalized if exporter is None else {}))
        if len(history) % 100 == 0:
            print('SPARSE_EXACT_PIVOTS', len(history), 'active_rows', len(active),
                  'seconds', round(time.monotonic()-start, 3), flush=True)
    remaining_rows = sorted(i for i in active if counts[i])
    remaining_columns = [j for j, s in enumerate(support) if s]
    print('DENSE_REMAINDER', len(remaining_rows), len(remaining_columns), 'pivots', len(history),
          'seconds', round(time.monotonic()-start, 3), flush=True)
    coefficients = [[Z]*nt for _ in range(nc)]
    if remaining_rows:
        col_index = {j: k for k, j in enumerate(remaining_columns)}
        mm = nmod_mat(len(remaining_rows), len(remaining_columns), prime)
        for h, i in enumerate(remaining_rows):
            for j, c in rows[i].items():
                if j < nc:
                    mm[h, col_index[j]] = value(c)
        chosen_columns = pivots(mm)
        chosen_rows = pivots(mm.transpose())
        rank = len(chosen_columns)
        assert len(chosen_rows) == rank
        assert 2*rank <= dense_cap, ('dense memory gate', 2*rank, dense_cap)
        if exporter is not None:
            return exporter.finish(rows, remaining_rows, remaining_columns, chosen_rows, chosen_columns)
        print('EXACT_SPARSE_DIXON_BEGIN', 2*rank, 'seconds', round(time.monotonic()-start, 3), flush=True)
        aa, bb = fmpq_mat(2*rank, 2*rank), fmpq_mat(2*rank, nt)
        for h, ri in enumerate(chosen_rows):
            row = rows[remaining_rows[ri]]
            for k, cj in enumerate(chosen_columns):
                u, v = row.get(remaining_columns[cj], Z)
                aa[h, k], aa[h, rank+k] = u, -v
                aa[rank+h, k], aa[rank+h, rank+k] = v, u-v
            for t in range(nt):
                bb[h, t], bb[rank+h, t] = row.get(nc+t, Z)
        solution = aa.solve(bb, algorithm='dixon')
        assert aa*solution == bb
        for h, cj in enumerate(chosen_columns):
            for t in range(nt):
                coefficients[remaining_columns[cj]][t] = solution[h, t], solution[rank+h, t]
    for j, row in reversed(history):
        for t in range(nt):
            c = row.get(nc+t, Z)
            for k, a in row.items():
                if k < nc and coefficients[k][t] != Z:
                    c = sub(c, mul(a, coefficients[k][t]))
            coefficients[j][t] = c
    print('EXACT_SPARSE_BACKSUBSTITUTED', round(time.monotonic()-start, 3), 'seconds', flush=True)
    return coefficients


def lift(scratch, degree=19, prebudget=300, maxfill=16384, batch=64, symmetric=False, exporter=None):
    start = time.monotonic()
    target_unit = 'tau^2*(tau-4)^2'
    columns, targets, monomials, factors = data(scratch, 'original', target_unit)
    nc, nt = len(columns)*(degree+1), len(targets)
    table = {}
    for i, polynomial in enumerate(columns):
        for m, c in polynomial.items():
            for d in range(max(len(c.u), len(c.v))):
                if c.u[d] or c.v[d]:
                    scalar = fmpq(c.u[d], c.d[0]), fmpq(c.v[d], c.d[0])
                    for shift in range(degree+1):
                        table.setdefault((m, d+shift), {})[i*(degree+1)+shift] = scalar
    for t, polynomial in enumerate(targets):
        for m, c in polynomial.items():
            for d in range(max(len(c.u), len(c.v))):
                if c.u[d] or c.v[d]:
                    table.setdefault((m, d), {})[nc+t] = fmpq(c.u[d], c.d[0]), fmpq(c.v[d], c.d[0])
    keys = sorted(table)
    rows = [table[m] for m in keys]
    if exporter is not None:
        exporter.bind(columns, targets, monomials, factors, keys, nc, nt, degree)
    del table
    print('SPARSE_COEFFICIENT_SYSTEM', len(rows), nc, 'entries', sum(map(len, rows)),
          'seconds', round(time.monotonic()-start, 3), flush=True)
    coefficients = solve(rows, nc, nt, prebudget, maxfill, batch=batch, symmetric=symmetric, exporter=exporter)
    if exporter is not None:
        return coefficients
    weights = []
    for i in range(len(columns)):
        for t in range(nt):
            block = [coefficients[i*(degree+1)+d][t] for d in range(degree+1)]
            denominator = math.lcm(*(int(q.denominator) for c in block for q in c))
            weights.append(CF(fmpz_poly([int(c[0].numerator)*(denominator//int(c[0].denominator)) for c in block]),
                              fmpz_poly([int(c[1].numerator)*(denominator//int(c[1].denominator)) for c in block]),
                              fmpz_poly([denominator])).encode())
    result = {'status': 'CANDIDATE_REQUIRES_EXACT_SOURCE_REPLAY', 'model': 9,
              'degree_bound': degree, 'localized_sources': True, 'target_unit': target_unit,
              'shape': [len(columns), nt], 'source_units': factors, 'weights': weights}
    errors, _, _ = replay(columns, targets, monomials, result)
    assert not errors, ('nonzero full polynomial source identity', errors[:5], len(errors))
    result['status'] = 'EXACT_ALL_ROW_LOCALIZED_POLYNOMIAL_A0_IDENTITIES'
    path = scratch/'polynomial_weights.json'
    path.write_text(json.dumps(result, separators=(',', ':')))
    print('PASS_ALL_CLOSED_LOCALIZED_A0_SOURCE_IDENTITY', round(time.monotonic()-start, 3), 'seconds', path, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--degree', type=int, default=19)
    parser.add_argument('--prebudget', type=int, default=300)
    parser.add_argument('--maxfill', type=int, default=16384)
    parser.add_argument('--batch', type=int, default=64)
    parser.add_argument('--symmetric', action='store_true')
    args = parser.parse_args()
    assert (0 <= args.degree <= 20 and 0 < args.prebudget <= 600
            and 0 < args.maxfill <= 65536 and 1 <= args.batch <= 128)
    lift(args.scratch.resolve(), args.degree, args.prebudget, args.maxfill, args.batch, args.symmetric)
