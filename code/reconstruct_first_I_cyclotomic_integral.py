#!/usr/bin/env python3
"""Reconstruct candidate polynomial weights; exact replay is still required."""
import argparse
import json
import math
from pathlib import Path
import time

from analyze_first_I_cyclotomic_integral import rational_reconstruction


def reconstruct(scratch, model):
    start = time.monotonic()
    data = json.loads((scratch/f'model{model}_residues.json').read_text())
    primes, rows, degree = data['primes'], data['residues'], data['degree']
    assert len(primes) == len(rows) >= 2
    length = len(rows[0])
    assert all(len(row) == length for row in rows)
    moduli, inverses, modulus = [], [], 1
    for p in primes[:-1]:
        moduli.append(modulus)
        inverses.append(pow(modulus, -1, p))
        modulus *= p
    fractions, failed = [], []
    holdout = primes[-1]
    for j in range(length):
        value = 0
        for p, row, m, inverse in zip(primes[:-1], rows[:-1], moduli, inverses):
            value += ((row[j]-value)*inverse % p)*m
        result = rational_reconstruction(value, modulus)
        if result is None or result[1] % holdout == 0 or result[0]*pow(result[1], -1, holdout) % holdout != rows[-1][j]:
            failed.append(j)
            fractions.append(None)
        else:
            fractions.append(result)
    print('RECONSTRUCTION_ONLY', model, 'values', length, 'failed', len(failed),
          'modulus_bits', modulus.bit_length(), 'seconds', round(time.monotonic()-start, 3), flush=True)
    if failed:
        return False
    weights = []
    stride = 2*(degree+1)
    for offset in range(0, length, stride):
        block = fractions[offset:offset+stride]
        denominator = math.lcm(*(d for n, d in block))
        u = [block[2*j][0]*(denominator//block[2*j][1]) for j in range(degree+1)]
        v = [block[2*j+1][0]*(denominator//block[2*j+1][1]) for j in range(degree+1)]
        weights.append([u, v, [denominator]])
    target = scratch/f'model{model}_candidate_weights.json'
    target.write_text(json.dumps({'status': 'CANDIDATE_REQUIRES_EXACT_SOURCE_REPLAY',
                                 'shape': [575, 2] if model == 8 else [710, 1],
                                 'degree': degree, 'weights': weights}, separators=(',', ':')))
    print('CANDIDATE', target, flush=True)
    return True


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--model', type=int, choices=[8, 9], required=True)
    args = parser.parse_args()
    raise SystemExit(0 if reconstruct(args.scratch.resolve(), args.model) else 1)
