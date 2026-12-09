#!/usr/bin/env python3
"""All closed S21 A0-kernel containment in the fixed excluded G6 image."""
import argparse
import json
from pathlib import Path
import time

from first_I_cyclotomic_field import CF, ONE, fold
from first_I_cyclotomic_PID_probe import ROOT, UNIT_POLYNOMIAL
from first_I_unit_lift_probe import generate
from verify_first_I_cyclotomic_A0 import sha
from verify_first_I_cyclotomic_exclusion import fixed_frame
from verify_first_I_cyclotomic_integral import verify as replay

CERTIFICATE = ROOT/'certificates/first_I_cyclotomic_kernel_polynomial.json'


def supported(poly, unit):
    assert poly
    while poly.degree() > 0:
        g = poly.gcd(unit)
        if g.degree() < 1:
            return False
        poly //= g
    return True


def verify(scratch):
    start = time.monotonic()
    cert = json.loads(CERTIFICATE.read_text())
    assert cert['status'] == 'EXACT_ALL_CLOSED_CYCLOTOMIC_A0_KERNEL_SOURCE_IDENTITIES'
    assert cert['degree_bound'] == 4 and cert['shape'] == [575, 2]
    assert cert['pinned_inputs'] == {p: sha(ROOT/p) for p in cert['pinned_inputs']}
    assert all(CF.decode(c).d.degree() == 0 and max(CF.decode(c).u.degree(), CF.decode(c).v.degree()) <= 4
               for c in cert['weights'])
    replay_result = replay(scratch/'source', CERTIFICATE, 8)
    unit = fold(UNIT_POLYNOMIAL)
    factors = generate(scratch/'S21_input')['S21_factors']
    product, constants = ONE, 0
    for text in factors:
        c = fold(text)
        assert c
        if max(c.u.degree(), c.v.degree()) > 0:
            product = product*c
        else:
            constants += 1
    assert constants == 15 and product == fold('-3*k^2')*unit
    model = json.loads((scratch/'source/work/5889_double_surface_conditional_model.json').read_text())
    export = json.loads((scratch/'source/work/5894_double_surface_conditional_source_report.json').read_text())
    contents = [model['embedding_common_denominator']]+model['parameter_contents']+export['extra_parameter_contents']
    assert len(contents) == 50
    for text in contents:
        c = fold(text)
        assert supported(c.u*c.u-c.u*c.v+c.v*c.v, unit.u) and supported(c.d, unit.u)
    linears = json.loads((scratch/'source/work/5900_conditional_parameter_module.json').read_text())['targets']
    rows = [[fold(c) for c in row['linear_coefficients']] for row in linears]
    assert rows[0][7] == fold('12*k*(k-1)')
    frame = json.loads((ROOT/'certificates/first_I_cyclotomic_exclusion.json').read_text())
    minor = CF.decode(fixed_frame(rows, frame))
    assert supported(minor.u*minor.u-minor.u*minor.v+minor.v*minor.v, unit.u)
    c = fold('k*tau*(k^2-1)*(tau-4)')
    assert supported(c.u*c.u-c.u*c.v+c.v*c.v, unit.u)
    result = {'status': cert['status'], 'all_closed_S21': True,
              'A0_necessity_used_as_hypothesis': True, 'all_660_coefficients': 'EXACT',
              'weights_tau_degree_at_most': 4, 'only_constant_integer_denominators': True,
              'all_50_normalizations_supported_at_U': True, 'fixed_G6_recognized': True,
              'negative_control': replay_result['negative_control'], 'seconds': time.monotonic()-start}
    (scratch/'uniform_kernel_report.json').write_text(json.dumps(result, indent=2)+'\n')
    print('PASS all closed cyclotomic S21 candidates with A0=0 lie in fixed G6 and are NON-AS;',
          round(result['seconds'], 3), 'seconds', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_uniform_kernel_verify')
    args = parser.parse_args()
    verify(args.scratch.resolve())
