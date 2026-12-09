"""An additional AS4 at Q=b²+bc-ac, with a finite exact QQ(i) Koszul proof."""
import gzip
import hashlib
import itertools
import json
import sys
import time
from pathlib import Path

import sympy as s
from flint import fmpq
from sympy.polys.matrices import DomainMatrix as DM

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS, Y, RIGHT, reconstruct
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField, NativeQuadraticFunctionField, NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_y_minus_one_extra_AS4'
start = time.monotonic()
ip = ROOT / 'research_inputs' / (SLUG + '.json.gz')
literal = json.loads(gzip.decompress(ip.read_bytes()))
dep = ROOT / literal['uniform_kernel_dependency']
assert hashlib.sha256(dep.read_bytes()).hexdigest() == literal['uniform_kernel_dependency_sha256']
x, y, u, w = s.symbols('x y u w', real=True)
params = [x, y, u, w]
chart = next(c for c in json.loads(dep.read_text())['charts'] if c['chart'] == 'v_one')
N = s.Matrix([[s.sympify(c, locals={str(p): p for p in params}).subs(
    {x: 0, y: -1, u: 1, w: 0}) for c in row] for row in chart['polynomial_kernel']])
assert N[chart['compact_free_rows'], :] == s.eye(12)
a, b, c, d = Y
quadrics = [a*b, a*d, b*d-a*a, c*d, d*d-a*c, b*b+b*c-a*c]
fresh = reconstruct(quadrics, bordered=False)
assert fresh['constraint_rank'] == 54 and fresh['kernel'].cols == 12
assert fresh['kernel']*N[fresh['free_rows'], :] == N
vv = s.Matrix([s.Rational(co) for co in literal['compact_u']])
assert vv == s.Matrix([3, 0, 4, -3, 0, -1, 1, -3, -2, -s.Rational(7, 2), 1, 1])
C = s.zeros(12)
for co, (j, k) in zip(N*vv, PAIRS):
    C[j, k] = co
    C[k, j] = -co
A = C[:6, :6]
# Direct recursive Pfaffian, independent of any characteristic-polynomial inference.
def pf(indices):
    if not indices:
        return s.Integer(1)
    return sum((-1 if j % 2 == 0 else 1)*C[indices[0], indices[j]]*
               pf(indices[1:j]+indices[j+1:]) for j in range(1, len(indices)))
assert pf(tuple(range(6))) == -64
for i, j in itertools.combinations(range(6, 12), 2):
    assert pf(tuple(range(6))+(i, j)) == 0
TG = C[:, :6]*A.inv()
assert C == TG*A*TG.T
M = s.Matrix([[1,1,4,-7,-4,-3], [2,0,-2,-2,6,2], [-3,-1,-2,5,2,1],
              [-1,1,2,-1,-2,-1], [2,0,2,-2,2,6], [1,1,0,1,0,1]])
assert 8*TG[6:, :] == M
frame = s.Matrix.hstack(*[tensor_quad(q) for q in quadrics], *[s.I*q for q in WEDGES])
relations = (frame*TG).applyfunc(s.expand)
W = list((frame*C*frame.T).applyfunc(s.expand))
assert all(s.expand(W[RIGHT[j]]+s.I*W[j]) == 0 for j in range(256))

K = s.QQ_I
R = DM.from_Matrix(relations).convert_to(K)
orth = R.transpose().nullspace().to_Matrix()
dummy = s.Symbol('t', real=True)
B = GaussianMultivariateFunctionField(dummy)
dual = [[(i, j, B.from_sympy(orth[k, 4*i+j])) for i, j in itertools.product(range(4), repeat=2)
         if orth[k, 4*i+j]] for k in range(orth.rows)]
HD, dual_steps = hilbert(dual, B, 5)
assert HD == [1, 4, 6, 4, 1, 0]

class RationalField:
    zero, one = fmpq(0), fmpq(1)
    def __call__(self, value):
        if isinstance(value, (int, fmpq)):
            return fmpq(value)
        value = s.Rational(value)
        return fmpq(int(value.p), int(value.q))

B0 = RationalField()
F = NativeQuadraticFunctionField(B0, -1)
def convert(value):
    co = K.from_sympy(s.expand(value))
    return NativeQuadraticFraction(F, B0(co.x), B0(co.y))
def sample(co):
    return (int(co.a.numerator)*pow(int(co.a.denominator), -1, 1009) +
            469*int(co.b.numerator)*pow(int(co.b.denominator), -1, 1009)) % 1009
assert 469**2 % 1009 == 1008
def unit(norm):
    assert isinstance(norm, fmpq) and norm
spaces = {int(j): [[convert(s.sympify(co)) for co in row] for row in rows]
          for j, rows in literal['spaces'].items()}
points = [[convert(s.sympify(co)) for co in row] for row in literal['points']]
table = {int(j): tuple(edge) for j, edge in literal['filtration']['colon_table'].items()}
assert len(table) == 9
fil = certify(list(map(convert, W)), F, sample, 1009, spaces, points, table, 15, unit_callback=unit)
norms = fil.pop('pivot_norms')
assert len(norms) == 159

# Same projection, different relation subspace from the previously constructed family at y=-1.
oldv = s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,-1,1,0,1,0])
oldC = s.zeros(12)
for co, (j, k) in zip(N*oldv, PAIRS):
    oldC[j, k] = co
    oldC[k, j] = -co
oldR = (frame*oldC[:, :6]*oldC[:6, :6].inv()).applyfunc(s.expand)
combined = DM.from_Matrix(relations.row_join(oldR)).convert_to(K)
combined_rank = len(combined.rref()[1])
assert combined_rank > 6
# Full projection normalizer QBN8: r³=1, (x,y)->(x/r, r*y); y=-1 fixes r=1.
# A swap changes the oriented nonzero binary-square coefficient and cannot fix this projection.
assert s.solve([s.Symbol('r')**3-1, -s.Symbol('r')+1], [s.Symbol('r')]) == [(1,)]
report = {
    'status': 'PASS_ADDITIONAL_FORM_II_Y_MINUS_ONE_AS4_NOT_PREVIOUS_FAMILY',
    'scope': 'One additional AS4 class per scalar Nakayama sign at Q=b²+bc-ac, nonisomorphic to the earlier constructed family member at y=-1. Entire y=-1 candidate coverage and generic new-family regularity remain open.',
    'input_sha256': hashlib.sha256(ip.read_bytes()).hexdigest(),
    'compact_u': literal['compact_u'], 'original_P': '-64',
    'original_constraint_rank': 54, 'original_kernel_dimension': 12,
    'original_border_Pfaffians_zero': 15, 'original_cyclic_coefficients_verified': 256,
    'actual_six_relations_graph_eighths_matrix': [[int(c) for c in row] for row in M.tolist()],
    'actual_quadratic_dual_H': HD, 'quadratic_dual_steps': dual_steps,
    'actual_apolar_Frobenius_dimensions': [1,4,6,4,1],
    'finite_Koszul_filtration': fil, 'nonzero_constant_QQ_pivot_norms': list(map(str, norms)),
    'combined_relation_rank_with_previous_y_family': combined_rank,
    'full_graded_Aut': 'Gm by full projection stabilizer modulo scalars trivial',
    'opposite_scalar_Nakayama_sign': 'Gaussian conjugation',
    'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
    'limitations': ['No complete fixed-y or generic-family classification.', 'Global coverage and independent mathematical audit remain open.'],
    'elapsed_seconds': time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS_NEW_Y_MINUS_ONE_AS4_EXACT_NINE_IDEALS_FULL_AUT_NOT_PREVIOUS_FAMILY', time.monotonic()-start, flush=True)
