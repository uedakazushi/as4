#!/usr/bin/env python3
"""Bounded-degree polynomial weights via one exact constant-field linear solve."""
import argparse
import json
import math
from pathlib import Path
import time

from flint import fmpq, fmpq_mat, fmpz_poly, nmod_mat
from first_I_cyclotomic_field import CF, ZERO
from first_I_cyclotomic_PID_probe import source_data
from first_I_cyclotomic_closed_point_lift import pivots
from verify_first_I_cyclotomic_integral import replay


def lift(scratch, model, degree, localized=False, target_unit=None):
    start = time.monotonic()
    generator = source_data
    if localized:
        from first_I_cyclotomic_localized_source import data
        generator = lambda path, kind: data(path, kind, target_unit)[:3]
    else:
        assert target_unit is None
    columns, targets, monomials = generator(scratch, 'kernel' if model == 8 else 'original')
    def expand(polynomial, shift=0):
        result = {}
        for m, c in polynomial.items():
            for d in range(max(len(c.u), len(c.v))):
                if c.u[d] or c.v[d]:
                    result[m, d+shift] = CF(fmpz_poly([int(c.u[d])]), fmpz_poly([int(c.v[d])]), c.d)
        return result
    cc = [expand(p, shift) for p in columns for shift in range(degree+1)]
    tt = [expand(p) for p in targets]
    rows = sorted({key for p in cc+tt for key in p})
    row_index = {m: i for i, m in enumerate(rows)}
    prime, omega = 1009, 374
    def value(c):
        return (int(c.u[0])+omega*int(c.v[0]))*pow(int(c.d[0]), -1, prime) % prime
    mm = nmod_mat(len(rows), len(cc), prime)
    for j, column in enumerate(cc):
        for m, c in column.items():
            mm[row_index[m], j] = value(c)
    print('COEFFICIENT_SYSTEM', model, degree, len(rows), len(cc), 'seconds', round(time.monotonic()-start, 3), flush=True)
    selected_columns = pivots(mm)
    for j, target in enumerate(tt):
        augmented = nmod_mat(len(rows), len(cc)+1, prime)
        for i in range(len(rows)):
            for k in range(len(cc)):
                augmented[i, k] = mm[i, k]
        for m, c in target.items():
            augmented[row_index[m], len(cc)] = value(c)
        assert augmented.rank() == len(selected_columns), ('degree bound fails modulo prime', model, degree, j)
        del augmented
    sub = nmod_mat([[mm[i, j] for j in selected_columns] for i in range(len(rows))], prime)
    selected_rows = pivots(sub.transpose())
    rank = len(selected_columns)
    assert len(selected_rows) == rank
    print('SELECTED_COEFFICIENT_MINOR', rank, 'QQ_dimension', 2*rank,
          'seconds', round(time.monotonic()-start, 3), flush=True)
    del mm, sub
    aa = fmpq_mat(2*rank, 2*rank)
    bb = fmpq_mat(2*rank, len(tt))
    selected_row_index = {rows[i]: h for h, i in enumerate(selected_rows)}
    for k, j in enumerate(selected_columns):
        for m, c in cc[j].items():
            if m not in selected_row_index:
                continue
            h = selected_row_index[m]
            u, v = fmpq(c.u[0], c.d[0]), fmpq(c.v[0], c.d[0])
            aa[h, k], aa[h, rank+k] = u, -v
            aa[rank+h, k], aa[rank+h, rank+k] = v, u-v
    for j, target in enumerate(tt):
        for m, c in target.items():
            if m in selected_row_index:
                h = selected_row_index[m]
                bb[h, j], bb[rank+h, j] = fmpq(c.u[0], c.d[0]), fmpq(c.v[0], c.d[0])
    print('EXACT_COEFFICIENT_DIXON_BEGIN', flush=True)
    solution = aa.solve(bb, algorithm='dixon')
    assert aa*solution == bb
    coefficients = [[ZERO]*len(tt) for _ in cc]
    for h, i in enumerate(selected_columns):
        for j in range(len(tt)):
            u, v = solution[h, j], solution[rank+h, j]
            denominator = math.lcm(int(u.denominator), int(v.denominator))
            coefficients[i][j] = CF(fmpz_poly([int(u.numerator)*(denominator//int(u.denominator))]),
                                     fmpz_poly([int(v.numerator)*(denominator//int(v.denominator))]),
                                     fmpz_poly([denominator]))
    weights = []
    for i in range(len(columns)):
        for j in range(len(tt)):
            block = [coefficients[i*(degree+1)+d][j] for d in range(degree+1)]
            denominator = math.lcm(*(int(c.d[0]) for c in block))
            weights.append(CF(fmpz_poly([int(c.u[0])*(denominator//int(c.d[0])) for c in block]),
                              fmpz_poly([int(c.v[0])*(denominator//int(c.d[0])) for c in block]),
                              fmpz_poly([denominator])).encode())
    result = {'status': 'CANDIDATE_REQUIRES_EXACT_SOURCE_REPLAY',
              'model': model, 'degree_bound': degree, 'localized_sources': localized,
              'target_unit': target_unit,
              'shape': [len(columns), len(targets)], 'weights': weights}
    errors, _, _ = replay(columns, targets, monomials, result)
    assert not errors, ('nonzero full polynomial coefficient identities', errors[:5], len(errors))
    result['status'] = 'EXACT_ALL_ROW_POLYNOMIAL_SOURCE_IDENTITIES'
    path = scratch/'polynomial_weights.json'
    path.write_text(json.dumps(result, separators=(',', ':')))
    print('PASS_FULL_EXACT_POLYNOMIAL_IDENTITIES', model, degree,
          'seconds', round(time.monotonic()-start, 3), path, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--model', type=int, choices=[8, 9], required=True)
    parser.add_argument('--degree', type=int, required=True)
    parser.add_argument('--localized', action='store_true')
    parser.add_argument('--target-unit')
    args = parser.parse_args()
    assert 0 <= args.degree <= 20
    lift(args.scratch.resolve(), args.model, args.degree, args.localized, args.target_unit)
