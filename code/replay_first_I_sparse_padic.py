#!/usr/bin/env python3
"""Turn native coordinates into a polynomial certificate only after fresh replay."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import time

from flint import fmpq, fmpz_poly
from first_I_cyclotomic_field import CF, ONE
from first_I_cyclotomic_localized_source import data
from verify_first_I_cyclotomic_integral import replay

ROOT = Path(__file__).resolve().parents[1]


def verify(scratch, encoded):
    start = time.monotonic()
    assert encoded['model'] == 9 and encoded['degree_bound'] == 19
    assert encoded['target_unit'] == 'tau^2*(tau-4)^2'
    columns, targets, monomials, factors = data(scratch, 'original', encoded['target_unit'])
    assert encoded['source_units'] == factors
    assert encoded['shape'] == [710, 1] and len(monomials) == 495
    assert all(CF.decode(c).d.degree() == 0 and
               max(CF.decode(c).u.degree(), CF.decode(c).v.degree()) <= 19 for c in encoded['weights'])
    errors, result, denominator = replay(columns, targets, monomials, encoded)
    assert not errors, ('nonzero ORIGINAL full source identity', errors[:5], len(errors))
    # Alter a genuine target; the same exact coefficient comparison must reject it.
    m = monomials[0]
    c = targets[0].get(m, CF())+ONE
    u, v = result[0].get(m, (fmpz_poly([]), fmpz_poly([])))
    assert u*int(c.d[0]) != c.u*denominator or v*int(c.d[0]) != c.v*denominator
    return {'status': 'EXACT_ORIGINAL_495_POLYNOMIAL_A0_IDENTITY', 'source_count': 710,
            'rows': 495, 'constant_integer_denominators_only': True,
            'negative_control': 'REJECTED', 'seconds': time.monotonic()-start}


def assemble(input_dir, scratch, output):
    metadata = json.loads((input_dir/'metadata.json').read_text())
    status = json.loads((input_dir/'native_status.json').read_text())
    assert status['status'] == 'EXACT_INTEGER_ALL_ROW_IDENTITY'
    assert metadata['degree_bound'] == 19 and metadata['rank'] <= 15000
    for name, digest in metadata['input_hashes'].items():
        assert hashlib.sha256((input_dir/name).read_bytes()).hexdigest() == digest
    selected = metadata['selected_columns']
    coefficients = [(fmpq(0), fmpq(0)) for _ in range(710*20)]
    lines = (input_dir/'coordinates.tsv').read_text().splitlines()
    assert len(lines) == len(selected) and len(set(selected)) == len(selected)
    for i, line in enumerate(lines):
        index, u, v = line.split()
        assert int(index) == i and 0 <= selected[i] < len(coefficients)
        coefficients[selected[i]] = fmpq(u), fmpq(v)
    weights = []
    for source_i in range(710):
        block = coefficients[20*source_i:20*(source_i+1)]
        den = math.lcm(*(int(q.denominator) for c in block for q in c))
        weights.append(CF(fmpz_poly([int(c[0].numerator)*(den//int(c[0].denominator)) for c in block]),
                          fmpz_poly([int(c[1].numerator)*(den//int(c[1].denominator)) for c in block]),
                          fmpz_poly([den])).encode())
    encoded = {'status': 'CANDIDATE_REQUIRES_FRESH_REPLAY', 'model': 9, 'degree_bound': 19,
               'localized_sources': True, 'target_unit': metadata['target_unit'], 'shape': [710, 1],
               'source_units': metadata['source_units'], 'weights': weights}
    report = verify(scratch, encoded)
    encoded['status'] = report['status']
    encoded['verification'] = report
    output.write_text(json.dumps(encoded, separators=(',', ':'))+'\n')
    print('PASS_FRESH_ORIGINAL_495_POLYNOMIAL_A0_REPLAY', report, output, flush=True)


if __name__ == '__main__':
    # Large exact coefficients are trusted numeric certificate data, not a web payload.
    sys.set_int_max_str_digits(0)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', type=Path)
    ap.add_argument('--scratch', type=Path, required=True)
    ap.add_argument('--output', type=Path)
    ap.add_argument('--certificate', type=Path)
    args = ap.parse_args()
    if args.certificate:
        opener = gzip.open if args.certificate.suffix == '.gz' else open
        with opener(args.certificate, 'rt') as handle:
            print(verify(args.scratch.resolve(), json.load(handle)))
    else:
        assert args.input and args.output
        assemble(args.input.resolve(), args.scratch.resolve(), args.output.resolve())
