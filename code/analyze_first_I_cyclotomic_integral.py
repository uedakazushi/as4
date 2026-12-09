#!/usr/bin/env python3
"""Check split modular lift consistency with a held-out prime (not a proof)."""
import argparse
import json
import math
from pathlib import Path
import random
from flint import fmpz_mpoly_ctx, fmpz_mpoly
from first_I_cyclotomic_PID_probe import ROOT


def rational_reconstruction(a, modulus):
    limit = math.isqrt(modulus//2)
    r0, r1, t0, t1 = modulus, a, 0, 1
    while abs(r1) > limit:
        q = r0//r1
        r0, r1, t0, t1 = r1, r0-q*r1, t1, t0-q*t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if not (0 < t1 <= limit and math.gcd(r1, t1) == 1 and (r1-a*t1) % modulus == 0):
        return None
    return r1, t1


def analyze(scratch, count=None, sample=1000):
    primes = json.loads((scratch/'primes.json').read_text())
    if count is not None:
        primes = primes[:count]
    assert len(primes) >= 2
    ctx = fmpz_mpoly_ctx.get(('tau',))
    for model, shape in [(8, [575, 2]), (9, [710, 1])]:
        residues, degree = [], None
        for prime in primes:
            roots = json.loads((scratch/f'roots_{prime}.json').read_text())
            pair = []
            for h in (0, 1):
                rows = []
                with (scratch/f'W{model}_{prime}_{h}.txt').open() as f:
                    assert list(map(int, f.readline().split())) == shape
                    for text in f:
                        dd = fmpz_mpoly(text.strip(), ctx).to_dict()
                        rows.append({int(e[0]): int(c) % prime for e, c in dd.items() if int(c) % prime})
                assert len(rows) == shape[0]*shape[1]
                pair.append(rows)
            current = max(max(row, default=-1) for rows in pair for row in rows)
            if degree is None:
                degree = current
            assert current == degree, ('different modular degree', model, prime, degree, current)
            inverse = pow((roots[1]-roots[0]) % prime, -1, prime)
            data = []
            for a, b in zip(*pair):
                for d in range(degree+1):
                    v = (b.get(d, 0)-a.get(d, 0))*inverse % prime
                    u = (a.get(d, 0)-roots[0]*v) % prime
                    data.extend([u, v])
            residues.append(data)
        (scratch/f'model{model}_residues.json').write_text(json.dumps(
            {'primes': primes, 'degree': degree, 'residues': residues}, separators=(',', ':')))
        indices = [j for j, c in enumerate(residues[0]) if c]
        random.Random(18).shuffle(indices)
        indices = indices[:sample]
        matches, found, maxnum, maxden = 0, 0, 0, 0
        for j in indices:
            a, modulus = 0, 1
            for prime, row in zip(primes[:-1], residues[:-1]):
                a += ((row[j]-a)*pow(modulus, -1, prime) % prime)*modulus
                modulus *= prime
            r = rational_reconstruction(a, modulus)
            if r is None:
                continue
            found += 1
            n, d = r
            p = primes[-1]
            if d % p and n*pow(d, -1, p) % p == residues[-1][j]:
                matches += 1
                maxnum, maxden = max(maxnum, abs(n).bit_length()), max(maxden, d.bit_length())
        print('MODULAR_ONLY', model, 'degree', degree, 'values', len(data), 'sample', len(indices),
              'RR_found', found, 'holdout_match', matches, 'bits', maxnum, maxden, flush=True)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/cyclotomic_integral_discovery')
    parser.add_argument('--count', type=int)
    parser.add_argument('--sample', type=int, default=1000)
    args = parser.parse_args()
    analyze(args.scratch.resolve(), args.count, args.sample)
