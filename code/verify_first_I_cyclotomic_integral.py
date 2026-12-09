#!/usr/bin/env python3
"""Replay polynomial source weights over Q(omega)[tau], without tau inverses."""
import argparse
import json
import math
from pathlib import Path
import time

from flint import fmpz_poly
from first_I_cyclotomic_field import CF, ZERO, ONE
from first_I_cyclotomic_PID_probe import source_data


def replay(columns, targets, monomials, encoded):
    """Return the full exact error, clearing only constant integer denominators."""
    nc, nt = len(columns), len(targets)
    assert encoded['shape'] == [nc, nt]
    weights = [CF.decode(c) for c in encoded['weights']]
    assert len(weights) == nc*nt
    assert all(c.d.degree() == 0 for c in weights)
    assert all(c.d.degree() == 0 for p in columns+targets for c in p.values())
    lw = math.lcm(*(int(c.d[0]) for c in weights))
    ls = math.lcm(*(int(c.d[0]) for p in columns for c in p.values()))
    denominator = lw*ls
    result = [{} for _ in targets]
    for i, column in enumerate(columns):
        scaled = {m: (c.u*(ls//int(c.d[0])), c.v*(ls//int(c.d[0]))) for m, c in column.items()}
        for j in range(nt):
            c = weights[i*nt+j]
            if not c:
                continue
            hu, hv = c.u*(lw//int(c.d[0])), c.v*(lw//int(c.d[0]))
            for m, (cu, cv) in scaled.items():
                u, v = result[j].get(m, (fmpz_poly([]), fmpz_poly([])))
                vv = hv*cv
                result[j][m] = u+hu*cu-vv, v+hu*cv+hv*cu-vv
    errors = []
    for j, target in enumerate(targets):
        assert set(result[j]) <= set(monomials) and set(target) <= set(monomials)
        for m in monomials:
            u, v = result[j].get(m, (fmpz_poly([]), fmpz_poly([])))
            c = target.get(m, ZERO)
            if u*int(c.d[0]) != c.u*denominator or v*int(c.d[0]) != c.v*denominator:
                errors.append((j, m))
    return errors, result, denominator


def verify(scratch, weights_path, model):
    start = time.monotonic()
    columns, targets, monomials = source_data(scratch, 'kernel' if model == 8 else 'original')
    encoded = json.loads(weights_path.read_text())
    errors, result, denominator = replay(columns, targets, monomials, encoded)
    assert not errors, ('nonzero exact source identity coefficients', errors[:5], len(errors))
    # Mutate an actual target coefficient while keeping the very same source
    # sum. This must be detected by the same integer comparison used above.
    m = monomials[0]
    c = targets[0].get(m, ZERO)+ONE
    u, v = result[0].get(m, (fmpz_poly([]), fmpz_poly([])))
    assert u*int(c.d[0]) != c.u*denominator or v*int(c.d[0]) != c.v*denominator
    print('PASS exact polynomial source identities', model, len(monomials)*len(targets),
          'coefficients, constant denominators only; mutated target rejected;',
          round(time.monotonic()-start, 3), 'seconds', flush=True)
    return {'model': model, 'rows': len(monomials), 'sources': len(columns),
            'targets': len(targets), 'exact_errors': 0, 'negative_control': 'REJECTED'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--weights', type=Path, required=True)
    parser.add_argument('--model', type=int, choices=[8, 9], required=True)
    args = parser.parse_args()
    verify(args.scratch.resolve(), args.weights.resolve(), args.model)
