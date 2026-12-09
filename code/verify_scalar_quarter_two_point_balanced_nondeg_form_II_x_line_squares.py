"""All-parameter x-line square necessities; exact QQ replay, no linear solve."""
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

import sympy as s
from flint import fmpq
from sympy.polys.matrices import DomainMatrix as DM

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_x_line_squares'
start = time.monotonic()
ip = ROOT / 'research_inputs' / (SLUG + '.json.gz')
literal = json.loads(gzip.decompress(ip.read_bytes()))
dep = ROOT / literal['uniform_kernel_dependency']
assert hashlib.sha256(dep.read_bytes()).hexdigest() == literal['uniform_kernel_dependency_sha256']
z = s.Symbol('z', real=True)
x, y, u, w = s.symbols('x y u w', real=True)
params = [x, y, u, w]
chart = next(c for c in json.loads(dep.read_text())['charts'] if c['chart'] == 'v_one')
old = s.Matrix([[s.sympify(c, locals={str(p): p for p in params}).subs(
    {x: z, y: 0, u: 1, w: 0}) for c in row] for row in chart['polynomial_kernel']])
assert old[chart['compact_free_rows'], :] == s.eye(12)
a, b, c, d = Y
fresh = reconstruct_unit_kernel(
    [a*b, a*d, b*d-a*a, c*d, d*d-a*c, b*b+b*c+z*a*a], (z,), ())
assert fresh['uniform_constraint_rank'] == 54
assert fresh['kernel'].cols == 12
assert (fresh['kernel'] * old[fresh['free_rows'], :] - old).applyfunc(s.expand) == s.zeros(66, 12)

basis = literal['basis']
parse = lambda rows: s.Matrix([[s.sympify(c, locals={'z': z}) for c in row] for row in rows])
N = parse(basis['polynomial_kernel'])
T = parse(basis['old_to_reduced_top_basis'])
assert N.shape == (66, 12) and T.shape == (12, 12)
assert all(s.Poly(c, z, domain=s.QQ).degree() <= 1 for c in N)
assert all(s.denom(s.cancel(c)) == 1 or not s.denom(s.cancel(c)).has(z) for c in T)
field = s.QQ.frac_field(z)
assert (DM.from_Matrix(old).convert_to(field)*DM.from_Matrix(T).convert_to(field)
        - DM.from_Matrix(N).convert_to(field)).is_zero_matrix
assert DM.from_Matrix(T).convert_to(field).det() == field.one
assert T[6, :] == s.eye(12)[6, :] and T[11, :] == s.eye(12)[11, :]

native = native_pfaffians(N, (z,), ())
assert native['unit_denominator_exponents'] == [0]
ctx = native['context']
g = ctx.gens()
P = native['SS']
assert P
descriptors = literal['source_descriptors']
assert len(descriptors) == 5940
assert len(literal['identities']) == 2
counts = []
for coordinate, identity in zip([6, 11], literal['identities']):
    answer = ctx.constant(0)
    seen = set()
    for term in identity:
        index = term['source']
        assert isinstance(index, int) and 0 <= index < len(descriptors) and index not in seen
        seen.add(index)
        indices, j, k = descriptors[index]
        assert len(indices) == 8 and indices == sorted(set(indices))
        assert all(isinstance(i, int) and 0 <= i < 12 for i in indices)
        assert isinstance(j, int) and 0 <= j < 12
        assert isinstance(k, int) and 0 <= k <= 2
        coefficient = fmpq(term['coefficient'])
        assert coefficient
        answer += coefficient * native['pfaffian'](tuple(indices)) * g[j] * g[-1]**k
    assert answer == P * g[coordinate]**2
    counts.append(len(seen))
    print('PASS_ORIGINAL_ALL_PARAMETER_QQ_SQUARE', coordinate, len(seen), flush=True)

report = {
    'status': 'PASS_ALL_CLOSED_FORM_II_X_LINE_TWO_SQUARE_NECESSITIES',
    'scope': 'Q=b²+bc+za² for EVERY closed z. On the original P-unit rank6 cyclic locus, original compact coordinates u6=u11=0. No complete x-line or AS classification.',
    'input_sha256': hashlib.sha256(ip.read_bytes()).hexdigest(),
    'uniform_full_constraint_rank': 54,
    'uniform_kernel_dimension': 12,
    'polynomial_change_determinant': '1',
    'original_compact_coordinates_unchanged': [6, 11],
    'identities': ['P*v6² = sum QQconstant*originalPf8*v_j*z^k',
                   'P*v11² = sum QQconstant*originalPf8*v_j*z^k'],
    'source_parameter_powers': [0, 1, 2],
    'nonzero_witness_terms': counts,
    'inverted_parameters': [],
    'CAS_required_for_this_replay': False,
    'finite_field_arithmetic_required_for_this_replay': False,
    'opposite_scalar_Nakayama_sign': 'Gaussian conjugation of the full rational identities',
    'proof_status': 'proof_written',
    'audit_status': 'pending',
    'novelty_status': 'unsearched',
    'limitations': ['Only two necessary equations; remaining ten coordinates unresolved.',
                    'Global classification and independent mathematical audit remain open.'],
    'elapsed_seconds': time.monotonic()-start,
}
(ROOT / 'certificates' / (SLUG + '_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS_ALL_CLOSED_FORM_II_X_LINE_SQUARE_NECESSITIES', time.monotonic()-start, flush=True)
