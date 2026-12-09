#!/usr/bin/env python3
"""Exact original-source AS exclusion at all ten low-degree closed poles."""
import argparse
import json
from pathlib import Path
import time

from flint import fmpz_poly
from first_I_cyclotomic_field import CF, ZERO, ONE, fold
from first_I_cyclotomic_PID_probe import ROOT, source_data, UNIT_POLYNOMIAL
from first_I_cyclotomic_closed_point_lift import specialize
from first_I_unit_lift_probe import generate
from verify_first_I_cyclotomic_integral import replay
from verify_first_I_cyclotomic_A0 import sha
from verify_first_I_cyclotomic_exclusion import fixed_frame

CERTIFICATE = ROOT/'certificates/first_I_cyclotomic_low_poles.json'


def verify(scratch):
    start = time.monotonic()
    cert = json.loads(CERTIFICATE.read_text())
    assert cert['status'] == 'EXACT_TEN_CLOSED_CYCLOTOMIC_LOW_DEGREE_POLE_AS_EXCLUSION'
    assert cert['pinned_inputs'] == {p: sha(ROOT/p) for p in cert['pinned_inputs']}
    expected = ['24', '-2*k', '2+2*k', '-8*k', '8+8*k']
    assert [p['tau'] for p in cert['points']] == expected
    assert cert['coefficient_polynomial'] == '(tau-24)*(tau^2-2*tau+4)*(tau^2-8*tau+64)'
    assert cert['closed_coefficient_pairs'] == 10
    unit = fold(UNIT_POLYNOMIAL)
    pole = fold(cert['coefficient_polynomial']).u
    assert pole.degree() == 5 and pole.gcd(pole.derivative()).degree() == 0
    old = json.loads((ROOT/'certificates/first_I_cyclotomic_closed_poles.json').read_text())
    boundary = fmpz_poly(old['factors']['18']['polynomial'])*fmpz_poly(old['factors']['32']['polynomial'])
    assert boundary.gcd(pole).degree() == 0
    s21 = generate(scratch/'S21_input')['S21_factors']
    product, constants = ONE, 0
    for text in s21:
        c = fold(text)
        assert c
        if max(c.u.degree(), c.v.degree()) > 0:
            product = product*c
        else:
            constants += 1
    assert constants == 15 and product == fold('-3*k^2')*unit
    models = {m: source_data(scratch/str(m), 'kernel' if m == 8 else 'original') for m in (8, 9)}
    model = json.loads((scratch/'9/work/5889_double_surface_conditional_model.json').read_text())
    export = json.loads((scratch/'9/work/5894_double_surface_conditional_source_report.json').read_text())
    normalizations = [model['embedding_common_denominator']]+model['parameter_contents']+export['extra_parameter_contents']
    assert len(normalizations) == 50
    linears = json.loads((scratch/'9/work/5900_conditional_parameter_module.json').read_text())['targets']
    rows = [[fold(c) for c in row['linear_coefficients']] for row in linears]
    frame = json.loads((ROOT/'certificates/first_I_cyclotomic_exclusion.json').read_text())
    minor = CF.decode(fixed_frame(rows, frame))
    values = [fold(s) for s in expected]
    assert all(values[i] != values[j] for i in range(5) for j in range(i))
    identities = 0
    for point, tau in zip(cert['points'], values):
        assert not specialize(CF(pole), tau)
        assert specialize(unit, tau) and specialize(minor, tau)
        assert all(specialize(fold(s), tau) for s in s21+normalizations)
        assert specialize(fold('k*tau*(k^2-1)*(tau-4)'), tau)
        assert specialize(rows[0][7], tau) == fold('12*k*(k-1)')
        for m, (source, target, monomials) in models.items():
            columns, targets = [[{e: specialize(c, tau) for e, c in p.items()} for p in group]
                                for group in (source, target)]
            assert all(targets)
            encoded = point['models'][str(m)]
            assert all(max(CF.decode(c).u.degree(), CF.decode(c).v.degree(), CF.decode(c).d.degree()) <= 0
                       for c in encoded['weights'])
            errors, image, denominator = replay(columns, targets, monomials, encoded)
            assert not errors, (point['tau'], m, errors[:5])
            # The real target is changed after calculating the source sum.
            e = monomials[0]
            c = targets[0].get(e, ZERO)+ONE
            u, v = image[0].get(e, (fmpz_poly([]), fmpz_poly([])))
            assert u*int(c.d[0]) != c.u*denominator or v*int(c.d[0]) != c.v*denominator
            identities += len(targets)
            print('PASS exact closed source identities', point['tau'], 'model', m,
                  'all', len(monomials)*len(targets), 'coefficients; mutated target rejected', flush=True)
    assert identities == 15
    result = {'status': cert['status'], 'closed_coefficient_pairs': 10,
              'all_row_source_identities': identities, 'all_coefficients_checked': 5775,
              'actual_target_corruptions_rejected': 10,
              'all_S21_and_50_model_normalizations_nonzero': True,
              'fixed_G6_recognized': True, 'other_closed_coefficients_asserted': False,
              'seconds': time.monotonic()-start}
    (scratch/'low_poles_report.json').write_text(json.dumps(result, indent=2)+'\n')
    print('PASS all ten additional closed coefficient pairs are NON-AS;', round(result['seconds'], 3), 'seconds', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_low_poles_verify')
    args = parser.parse_args()
    verify(args.scratch.resolve())
