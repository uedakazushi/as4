#!/usr/bin/env python3
"""Cancel D exactly after replacing source1535 by each of four extra sources.

These are polynomial divisions, not point tests or a new Groebner claim.
Together with the parent identities and the four source relations they produce
new membership witnesses whose residual denominators are the four G polynomials.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import time

from flint import fmpz_mpoly_ctx, fmpz_mpoly, fmpz_poly, nmod_poly

ROOT = Path(__file__).resolve().parents[1]
STEM = ('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'
        'double_cubic_generic_three_linear_necessity_target')
RANK = 'research_inputs/first_I_source_rank_relations.json.gz'


def sha(name):
    with (ROOT/name).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def primitive_in_tau(poly):
    rows = {}
    for (a, b), c in poly.to_dict().items():
        rows.setdefault(a, {})[b] = int(c)
    content = fmpz_poly([])
    for row in rows.values():
        content = content.gcd(fmpz_poly([row.get(b, 0) for b in range(max(row)+1)]))
    assert content.degree() == 0


def verify():
    started = time.monotonic()
    ctx = fmpz_mpoly_ctx.get(('k', 'tau'))
    k, tau = ctx.gens()
    rank = json.loads(gzip.decompress((ROOT/RANK).read_bytes()))
    report = json.loads((ROOT/'certificates/first_I_source_rank.json').read_text())
    normalizers = dict(zip(report['exact_all_row_replay']['column_keys'],
                           report['exact_all_row_replay']['normalizers']))
    assert report['pinned_inputs'][RANK] == sha(RANK)
    D = fmpz_mpoly(json.loads((ROOT/'certificates/first_I_finite_linear_exceptions.json').read_text())['D'], ctx)
    H = fmpz_mpoly(rank['H'], ctx)
    assert H == k*(k+2)*(2*k+1)*tau*(tau-4)**2*D
    j = rank['basis_source_keys'].index(1535)
    units = [-1440*k*(k+2)*(tau-4),
             -1440*k*(k+2)*(2*k+1)*(tau-4),
             -1440*k*(k+2)*(2*k+1)*(tau-4),
             1440*k**2*(k+2)*(2*k+1)*(tau-4)**2]
    relations = []
    G = []
    for record, unit in zip(rank['records'], units):
        N = [fmpz_mpoly(text, ctx) for text in record['basis_numerators']]
        g = N[j]//unit
        assert g*unit == N[j]
        relations.append(N)
        G.append(g)
    divisibilities = []
    parents = [f'{STEM}{target}_integer_witness.json.gz' for target in range(2)]
    for target, name in enumerate(parents):
        parent = json.loads(gzip.decompress((ROOT/name).read_bytes()))
        den = fmpz_mpoly(parent['common_denominator'], ctx)
        if target == 0:
            expected = 11520*k**6*(2*k+1)*tau*(tau-2)*(tau-4)**2
        else:
            expected = 1920*k**6*(2*k+1)*(tau-4)**2
        assert expected*D == den
        B = []
        for key, text in zip(rank['basis_source_keys'], parent['cleared_residual_source_numerators']):
            m, b, a, c = normalizers[key]
            assert 32 >= m
            B.append(fmpz_mpoly(text, ctx)*k**(32-m)*(k+2)**b*(2*k+1)**a*tau**c)
        assert len(B) == 300
        for rel, N in enumerate(relations):
            for i in range(300):
                product = B[i]*N[j]-B[j]*N[i]
                quotient = product//D
                assert quotient*D == product, (target, rel, i)
            # The new-source coefficient is B[j]*c*H/D and is polynomial too.
            new_coefficient = B[j]*int(rank['records'][rel]['H_scalar'])*(H//D)
            assert new_coefficient*D == B[j]*int(rank['records'][rel]['H_scalar'])*H
            divisibilities.append({'target_key': parent['target_key'],
                                   'extra_source_key': rank['records'][rel]['extra_source_key'],
                                   'old_source_replaced': 1535,
                                   'all_300_differences_exactly_divisible': True})
            print(f'PASS D cancellation target{target} relation{rel}; {time.monotonic()-started:.2f}s', flush=True)
    # No common curve: exact tau-content and a full-degree Sylvester witness.
    for polynomial in (D, G[0]):
        primitive_in_tau(polynomial)
    specialized = []
    for polynomial in (D, G[0]):
        coefficients = [0]*(polynomial.degrees()[0]+1)
        for (a, b), c in polynomial.to_dict().items():
            coefficients[a] = (coefficients[a]+int(c)*pow(3, b, 1009)) % 1009
        specialized.append(nmod_poly(coefficients, 1009))
    assert [p.degree() for p in specialized] == [39, 40]
    assert specialized[0].gcd(specialized[1]).degree() == 0
    inputs = [RANK, *parents, 'certificates/first_I_source_rank.json',
              'certificates/first_I_finite_linear_exceptions.json',
              'certificates/first_I_parent_dependency_replay.json']
    return {'status': 'PASS_EXACT_CURVE_EXTENSION_BY_FOUR_SOURCE_REPLACEMENTS',
            'inputs': {p: sha(p) for p in inputs},
            'source_replaced': 1535, 'divisibilities': divisibilities,
            'new_residual_denominators_G': list(map(str, G)),
            'G_degrees_k_tau': [list(map(int, g.degrees())) for g in G],
            'N1535_units': list(map(str, units)),
            'coprimality_witness': {'prime': 1009, 'tau': 3, 'degrees': [39, 40],
                                   'coefficients': [list(map(int, p.coeffs())) for p in specialized],
                                   'gcd_degree': 0},
            'finite_exception_ideal': '(D,G0,G1,G2,G3) on S21',
            'point_bound_k_tau': 3159,
            'limits': ['The residual finite set is not excluded.',
                       'No characteristic-zero length is inferred from finite-field saturation.',
                       'No AS sufficiency, original candidate exhaustion or complete classification.']}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = verify()
    path = ROOT/'certificates/first_I_curve_extension.json'
    if args.write_certificate:
        path.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(path.read_text()) == result
    print(result['status'])
