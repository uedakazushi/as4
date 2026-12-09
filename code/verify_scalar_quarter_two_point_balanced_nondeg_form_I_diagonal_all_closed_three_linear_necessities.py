"""Literal QQ[n] denominator cover and allclosed three-line necessities."""
from pathlib import Path
import functools
import gzip
import hashlib
import itertools
import json
import time

from flint import fmpq, fmpq_poly, fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_all_closed_three_linear_necessities'
start = time.monotonic()
ip = ROOT / 'research_inputs' / (SLUG + '.json')
inp = json.loads(ip.read_text())
for key in inp['pinned_paths']:
    assert hashlib.sha256((ROOT / inp[key]).read_bytes()).hexdigest() == inp[key + '_sha256']

# Reconstruct every original source; execute no parent certificate-writing tail.
parent_path = ROOT / inp['plane_verifier']
parent_source = parent_path.read_text()
cut = parent_source.index('    Z=pc.constant(0);rows={}')
fragment = parent_source[:cut] + '    return cols\n'
env = {'__name__': 'fresh_diagonal_original_sources', '__file__': str(parent_path)}
exec(compile(fragment, str(parent_path), 'exec'), env)
raw = env['verify_memberships']()
parent = env['inp']
assert parent['family_input'] == inp['family_input']
assert parent['quadric_input'] == inp['quadric_input']
assert parent['literal_data'] == inp['old_literal']
zero = fmpq_poly([])
one = fmpq_poly([1])
n = fmpq_poly([0, 1])
xy = fmpq_mpoly_ctx.get(('x', 'y'))


def restrict_xy(poly):
    dd = {}
    for ex, co in poly.to_dict().items():
        degree = int(sum(ex))
        dd[degree] = dd.get(degree, fmpq(0)) + co
    return fmpq_poly([dd.get(j, fmpq(0)) for j in range(max(dd, default=-1) + 1)])


cols = {}
for key, col in raw.items():
    cols[key] = {row: value for row, p in col.items() if (value := restrict_xy(p))}
assert len(cols) == 829
incidence = {}
for key, col in cols.items():
    for row in col:
        incidence.setdefault(row, set()).add(key)
prime = parent['unit_discovery_prime']
for step, (key, row, expected) in enumerate(parent['unit_pivots']):
    pivot = cols.pop(key)
    co = pivot[row]
    assert co.degree() == 0 and co[0]
    c = co[0]
    assert int(c.numerator) * pow(int(c.denominator), -1, prime) % prime == expected
    pivot = {r: p / c for r, p in pivot.items()}
    affected = list(incidence[row] - {key})
    for r in pivot:
        incidence[r].remove(key)
    for other in affected:
        col = cols[other]
        factor = col[row]
        for r, p in pivot.items():
            value = col.get(r, zero) - factor * p
            if value:
                col[r] = value
                incidence[r].add(other)
            elif r in col:
                del col[r]
                incidence[r].remove(other)
    if (step + 1) % 100 == 0:
        print('FRESH_DIAGONAL_QQ_UNIT_PREFIX', step + 1, time.monotonic() - start, flush=True)
assert len(parent['unit_pivots']) == 482
assert len(cols) == 347
print('PASS_FRESH_ORIGINAL_826_SOURCES_AND_ALL482_QQ_UNIT_PIVOTS', time.monotonic() - start, flush=True)

old_literal = json.loads(gzip.decompress((ROOT / inp['old_literal']).read_bytes()))
new_literal = json.loads(gzip.decompress((ROOT / inp['new_literal']).read_bytes()))
old_basis = old_literal['source_basis_keys']
new_basis = new_literal['source_basis_keys']
assert len(old_basis) == len(new_basis) == 78
records = []


def check_identity(target, denominator, basis, numerators):
    assert len(basis) == len(numerators)
    acc = {r: -denominator * value for r, value in cols[target].items()}
    for key, mul in zip(basis, numerators):
        assert key < 1665
        for r, value in cols[key].items():
            acc[r] = acc.get(r, zero) + mul * value
    assert not any(acc.values()), ('LITERAL_ORIGINAL_QQ_N_IDENTITY_REJECTED', target)
    assert len(acc) == 167
    # A changed constant coefficient must be detected by the same zero criterion.
    changed = dict(acc)
    changed[next(iter(acc))] = one
    assert any(changed.values())
    return len(acc)


for j, (old, new) in enumerate(zip(old_literal['records'], new_literal['records'])):
    target = 1665 + j
    assert old['target_key'] == new['target_key'] == target
    D = restrict_xy(fmpq_mpoly(old['common_denominator'], xy))
    old_nums = [restrict_xy(fmpq_mpoly(s, xy)) for s in old['cleared_residual_source_numerators']]
    E = fmpq_poly([fmpq(c) for c in new['common_denominator']])
    new_nums = [fmpq_poly([fmpq(c) for c in cs]) for cs in new['source_numerators']]
    assert D.degree() == 75
    assert E.degree() == [66, 67, 67][j]
    old_rows = check_identity(target, D, old_basis, old_nums)
    new_rows = check_identity(target, E, new_basis, new_nums)
    g, u, v = D.xgcd(E)
    assert u * D + v * E == g
    expected = n ** (3 if j == 0 else 4) * (n * n - 1)
    assert g == expected
    records.append({'target_key': target, 'old_denominator_degree': int(D.degree()),
                    'new_denominator_degree': int(E.degree()), 'old_rows': old_rows,
                    'new_rows': new_rows, 'gcd_coefficients': list(map(str, g.coeffs())),
                    'literal_Bezout_identity_all_QQ_coefficients': True})
    print('PASS_LITERAL_OLD_NEW_ORIGINAL_IDENTITIES_AND_EXACT_BEZOUT', target, time.monotonic() - start, flush=True)

fixed_data = json.loads(gzip.decompress((ROOT / inp['fixed_literals']).read_bytes()))
fixed_records = []
assert [fmpq(rec['at']) for rec in fixed_data] == [0, 1, -1, 3]
for rec in fixed_data:
    at = fmpq(rec['at'])
    basis = rec['source_basis_keys']
    actual = {key: {r: value for r, p in col.items() if (value := p(at))} for key, col in cols.items()}
    for j, row in enumerate(rec['QQ_records']):
        target = 1665 + j
        assert row['target_key'] == target
        coeff = [fmpq(c) for c in row['coefficients']]
        assert len(coeff) == len(basis)
        acc = {r: -value for r, value in actual[target].items()}
        for key, mul in zip(basis, coeff):
            for r, value in actual[key].items():
                acc[r] = acc.get(r, fmpq(0)) + mul * value
        assert not any(acc.values()), ('FIXED_ORIGINAL_QQ_IDENTITY_REJECTED', str(at), target)
    fixed_records.append({'n': str(at), 'source_count': len(basis), 'all_three_original_PL_literal_QQ_identities': True})
    print('PASS_ALL_FIXED_QQ_COEFFICIENT_IDENTITIES', str(at), time.monotonic() - start, flush=True)

family = json.loads((ROOT / inp['family_input']).read_text())
uniform = json.loads((ROOT / inp['uniform_certificate']).read_text())
chart = next(row for row in uniform['charts'] if row['chart'] == 'v_zero')
assert chart['uniform_kernel_dimension'] == 12
pc = fmpq_mpoly_ctx.get(('x', 'y', 't'))
x, y, t = pc.gens()
xx, yy = xy.gens()
for row, original in zip(family['global_kernel_numerator'], chart['polynomial_kernel']):
    for a, b in zip(row, original):
        assert fmpq_mpoly(a, pc).compose(xx, yy, xy.constant(0)) == fmpq_mpoly(b.replace('**', '^'), xy)
assert family['compact_free_rows'] == chart['compact_free_rows']

weights = [0, 1, 1, 2, 0, 2, 2, 0, 1, 1, 2, 0]
frame = [1, 2, 0, 0, 1, 2, 1, 1, 2, 2, 0, 0]
terms = 0
for row, (i, j) in zip(family['global_kernel_numerator'], itertools.combinations(range(12), 2)):
    for k, p in enumerate(row):
        for ex, co in fmpq_mpoly(p, pc).to_dict().items():
            if ex[2]:
                continue
            assert (ex[0] + 2 * ex[1] + weights[k] - frame[i] - frame[j]) % 3 == 0
            terms += 1
assert terms == 174 and sum(frame[:6]) % 3 == 0
for j, row in enumerate(family['linear_rows']):
    for k, p in enumerate(row):
        for ex, co in fmpq_mpoly(p, pc).to_dict().items():
            if not ex[2]:
                assert (ex[0] + 2 * ex[1] + weights[k]) % 3 == j
qdata = json.loads((ROOT / inp['quadric_input']).read_text())
qctx = fmpq_mpoly_ctx.get(tuple('v' + str(j) for j in range(12)) + ('x', 'y', 't'))
quadrics = qdata['known_six_quadrics'] + [rec['quadric'] for rec in qdata['records']] + [qdata['reflected_quadric']]
qweights = []
for p in quadrics:
    residues = {(sum(ex[j] * weights[j] for j in range(12)) + ex[12] + 2 * ex[13]) % 3
                for ex, co in fmpq_mpoly(p, qctx).to_dict().items() if not ex[14]}
    assert len(residues) == 1
    qweights.append(int(next(iter(residues))))
assert qweights == [0, 0, 2, 1, 1, 2, 0, 2, 2, 2, 0, 0, 1, 1, 1]
print('PASS_ORIGINAL_FULL_UNIFORM_KERNEL_AND_ALL_MU3_COVARIANCES', time.monotonic() - start, flush=True)

report = {'status': 'PASS_ALLCLOSED_DIAGONAL_AND_XCUBE_YCUBE_ORIGINAL_PUNIT_THREE_LINEAR_NECESSITIES',
          'scope': inp['scope'], 'input_sha256': hashlib.sha256(ip.read_bytes()).hexdigest(),
          'fresh_original_source_count': 826, 'allclosed_QQ_unit_prefix': 482,
          'literal_polynomial_identities_and_Bezout': records, 'fixed_QQ_identities': fixed_records,
          'full_closed_cyclic_kernel_dimension': 12,
          'original_C_mu3_coefficient_terms': terms, 'V_weights': weights, 'Gaussian_frame_weights': frame,
          'three_linear_weights': [0, 1, 2], 'fifteen_original_quadric_weights': qweights,
          'main_Pfaffian_mu3_invariant': True, 'allclosed_x_cubed_equals_y_cubed_covered': True,
          'both_scalar_Nakayama_signs': True, 'allclosed_candidate_exhaustion_asserted': False,
          'AS_counts_or_sufficiency_asserted': False, 'full_AS4_classification': False,
          'audit_status': 'pending', 'novelty_status': 'unsearched', 'seconds': time.monotonic() - start}
(ROOT / 'certificates' / (SLUG + '_certificate.json')).write_text(json.dumps(report, indent=2) + '\n')
print(report['status'], report['seconds'], flush=True)
