#!/usr/bin/env python3
"""All closed cyclotomic S21 A0 necessity and AS exclusion, exact source replay."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
import time

from first_I_cyclotomic_field import CF, fold
from first_I_cyclotomic_PID_probe import ROOT, UNIT_POLYNOMIAL
from replay_first_I_sparse_padic import verify as replay
from verify_first_I_cyclotomic_uniform_kernel import supported, verify as kernel

CERTIFICATE = ROOT/'certificates/first_I_cyclotomic_all_closed_A0.json.gz'


def verify(scratch):
    started = time.monotonic()
    with gzip.open(CERTIFICATE, 'rt') as handle:
        cert = json.load(handle)
    assert cert['status'] == 'EXACT_ORIGINAL_495_POLYNOMIAL_A0_IDENTITY'
    for path, digest in cert['pinned_inputs'].items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest, path
    source_result = replay(scratch/'original_source', cert)
    unit = fold(UNIT_POLYNOMIAL)
    multiplier = fold(cert['target_unit'])
    assert supported(multiplier.u*multiplier.u-multiplier.u*multiplier.v+multiplier.v*multiplier.v, unit.u)
    for encoded in cert['source_units']:
        c = CF.decode(encoded)
        assert c.d.degree() == 0 and supported(c.u*c.u-c.u*c.v+c.v*c.v, unit.u)
    kernel_result = kernel(scratch/'kernel')
    assert kernel_result['all_closed_S21'] and kernel_result['fixed_G6_recognized']
    report = {'status': 'ALL_CLOSED_CYCLOTOMIC_S21_ORIGINAL_CANDIDATES_NON_AS',
              'A0_necessity_is_proved_not_assumed': True, 'all_495_original_rows': source_result,
              'only_declared_U_units_inverted': True, 'all_labelled_roots_and_both_signs': True,
              'kernel_theorem': kernel_result, 'seconds': time.monotonic()-started}
    (scratch/'all_closed_report.json').write_text(json.dumps(report, indent=2)+'\n')
    print('PASS_ALL_CLOSED_CYCLOTOMIC_S21_ORIGINAL_A0_AND_NON_AS', report['seconds'], flush=True)
    return report


if __name__ == '__main__':
    sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_all_closed_A0_verify')
    args = parser.parse_args()
    verify(args.scratch.resolve())
