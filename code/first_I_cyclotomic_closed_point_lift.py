#!/usr/bin/env python3
"""Find and replay positive closed-point source identities over Q(omega)."""
import argparse
import json
from pathlib import Path
import time

from flint import fmpq, fmpq_mat, fmpz_poly, nmod_mat
from first_I_cyclotomic_field import CF, ZERO, fold
from first_I_cyclotomic_PID_probe import source_data
from verify_first_I_cyclotomic_integral import replay


def specialize(c, tau):
    assert c.d.degree() == 0
    result = ZERO
    for j in reversed(range(max(len(c.u), len(c.v)))):
        result = result*tau+CF(fmpz_poly([int(c.u[j])]), fmpz_poly([int(c.v[j])]))
    return result*CF(fmpz_poly([1]), d=c.d)


def pivots(matrix):
    rr, rank = matrix.rref()
    return [next(j for j in range(matrix.ncols()) if rr[i, j]) for i in range(rank)]


def lift(scratch, model, tau_text):
    start = time.monotonic()
    tau = fold(tau_text)
    assert max(tau.u.degree(), tau.v.degree(), tau.d.degree()) == 0
    columns, targets, monomials = source_data(scratch, 'kernel' if model == 8 else 'original')
    columns, targets = [[{m: specialize(c, tau) for m, c in p.items()} for p in group]
                        for group in (columns, targets)]
    prime, omega = 1009, 374
    def value(c):
        return (int(c.u[0])+omega*int(c.v[0]))*pow(int(c.d[0]), -1, prime) % prime
    mm = nmod_mat([[value(p.get(m, ZERO)) for p in columns] for m in monomials], prime)
    selected_columns = pivots(mm)
    selected_matrix = nmod_mat([[mm[i, j] for j in selected_columns] for i in range(len(monomials))], prime)
    selected_rows = pivots(selected_matrix.transpose())
    rank = len(selected_columns)
    assert len(selected_rows) == rank
    print('SELECTED_CLOSED_MINOR', model, tau_text, rank, 'seconds', round(time.monotonic()-start, 3), flush=True)
    aa = fmpq_mat(2*rank, 2*rank)
    bb = fmpq_mat(2*rank, len(targets))
    for h, i in enumerate(selected_rows):
        m = monomials[i]
        for k, j in enumerate(selected_columns):
            c = columns[j].get(m, ZERO)
            u, v = fmpq(c.u[0], c.d[0]), fmpq(c.v[0], c.d[0])
            aa[h, k], aa[h, rank+k] = u, -v
            aa[rank+h, k], aa[rank+h, rank+k] = v, u-v
        for j, target in enumerate(targets):
            c = target.get(m, ZERO)
            bb[h, j], bb[rank+h, j] = fmpq(c.u[0], c.d[0]), fmpq(c.v[0], c.d[0])
    print('EXACT_DIXON_BEGIN', model, tau_text, flush=True)
    solution = aa.solve(bb, algorithm='dixon')
    assert aa*solution == bb
    weights = [ZERO]*(len(columns)*len(targets))
    for h, i in enumerate(selected_columns):
        for j in range(len(targets)):
            u, v = solution[h, j], solution[rank+h, j]
            weights[i*len(targets)+j] = CF(fmpz_poly([int(u.numerator)*int(v.denominator)]),
                                         fmpz_poly([int(v.numerator)*int(u.denominator)]),
                                         fmpz_poly([int(u.denominator)*int(v.denominator)]))
    result = {'status': 'CANDIDATE_REQUIRES_EXACT_SOURCE_REPLAY', 'model': model,
              'tau': tau_text, 'shape': [len(columns), len(targets)],
              'weights': [c.encode() for c in weights],
              'selected_columns': selected_columns, 'selected_rows': selected_rows}
    errors, image, den = replay(columns, targets, monomials, result)
    assert not errors, ('closed-point full source identity failed', errors[:5], len(errors))
    result['status'] = 'EXACT_ALL_ROW_CLOSED_POINT_SOURCE_IDENTITIES'
    path = scratch/'closed_point_weights.json'
    path.write_text(json.dumps(result, separators=(',', ':')))
    print('PASS_FULL_EXACT_CLOSED_POINT', model, tau_text, len(monomials)*len(targets),
          'coefficients', 'seconds', round(time.monotonic()-start, 3), path, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--model', type=int, choices=[8, 9], required=True)
    parser.add_argument('--tau', required=True)
    args = parser.parse_args()
    lift(args.scratch.resolve(), args.model, args.tau)
