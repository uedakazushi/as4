"""Finite premises for generic Koszul specialization, and conditional AS-member isomorphisms.

No claim of AS regularity at every closed parameter: see the written bar-complex proof.
"""
import hashlib
import itertools
import json
import sys
import time
from functools import lru_cache
from pathlib import Path

import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_minus_one_extra_AS4 as closed
from scalar_quarter_fixed_projection_kernel import PAIRS, Y, RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family'
start = time.monotonic()
ip = ROOT/'research_inputs'/(SLUG+'.json')
literal = json.loads(ip.read_text())
for pathkey, shakey in [('uniform_kernel_dependency', 'uniform_kernel_dependency_sha256'),
                        ('closed_AS_input', 'closed_AS_input_sha256')]:
    assert hashlib.sha256((ROOT/literal[pathkey]).read_bytes()).hexdigest() == literal[shakey]
r = s.Symbol('r', real=True)
K = s.QQ_I.frac_field(r)
uu = s.Matrix([s.sympify(co, locals={'r': r}) for co in literal['u']])
assert uu[11] == 1
assert uu.subs(r, -2).applyfunc(s.expand) == closed.vv
x, y, u, w = s.symbols('x y u w', real=True)
params = [x, y, u, w]
ch = next(c for c in json.loads((ROOT/literal['uniform_kernel_dependency']).read_text())['charts'] if c['chart'] == 'v_one')
N = s.Matrix([[s.sympify(co, locals={str(p): p for p in params}).subs(
    {x: 0, y: -r*r/4, u: 1, w: 0}) for co in row] for row in ch['polynomial_kernel']])
C = s.zeros(12)
for co, (j, k) in zip(N*uu, PAIRS):
    C[j, k] = s.cancel(co)
    C[k, j] = -C[j, k]
CC = DM.from_Matrix(C).convert_to(K)
values = CC.to_list()
@lru_cache(None)
def pf(indices):
    if not indices:
        return K.one
    return sum(((-1 if j % 2 == 0 else 1)*values[indices[0]][indices[j]]*
                pf(indices[1:j]+indices[j+1:]) for j in range(1, len(indices))), K.zero)
P = pf(tuple(range(6)))
expected = -(r**3-8)**4*(3*r**3+8)/(32*r**9)
assert P == K.from_sympy(expected)
for i, j in itertools.combinations(range(6, 12), 2):
    assert not pf(tuple(range(6))+(i, j))
A = CC.extract(range(6), range(6))
TG = CC.extract(range(12), range(6))*A.inv()
assert (CC-TG*A*TG.transpose()).is_zero_matrix
a, b, c, d = Y
frame = DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q) for q in
    [a*b, a*d, b*d-a*a, c*d, d*d-a*c, b*b+b*c-r*r*a*c/4]],
    *[s.I*q for q in WEDGES])).convert_to(K)
relations = frame*TG
WW = frame*CC*frame.transpose()
W = [co for row in WW.to_list() for co in row]
ii = K.convert(s.I)
assert all(W[RIGHT[j]]+ii*W[j] == K.zero for j in range(256))
assert C.subs(r, -2).applyfunc(s.expand) == closed.C
assert s.Matrix([[s.expand(K.to_sympy(co).subs(r, -2)) for co in row]
                 for row in relations.to_list()]) == closed.relations

D = s.Poly(r*(r**3-8)*(3*r**3+8), r, domain=s.QQ_I)
assert D.eval(-2) != 0
denominators = set()
for row in relations.to_list():
    for co in row:
        den = s.Poly(co.denom.as_expr(), r, domain=s.QQ_I)
        denominators.add(str(s.factor(den.as_expr())))
        while den.degree() > 0:
            common = den.gcd(D)
            assert common.degree() > 0, ('UnexpectedActualRelationPole', den)
            den = den.exquo(common)

# Exact full mu3 covariance of normalized top coordinates. Parameter y maps to zeta*y.
zeta = s.Symbol('zeta')
characters = [0,2,1,0,2,1,1,0,2,0,2,1]
for j, co in enumerate(uu):
    numerator, denominator = s.together(co.subs(r, zeta*zeta*r)-zeta**(characters[j]-1)*co).as_numer_denom()
    assert s.rem(s.Poly(numerator, zeta), s.Poly(zeta**3-1, zeta)).is_zero
    assert s.Poly(denominator, r, zeta).terms() and len(s.Poly(denominator, r, zeta).terms()) == 1
assert s.cancel(uu[9]-uu[9].subs(r, -r)-5*r/2) == 0

report = {
    'status': 'PASS_FINITE_PREMISES_GEOMETRIC_GENERIC_EXTRA_AS4_AND_CONDITIONAL_ISOMORPHISMS',
    'scope': 'For geometric generic r this explicit Q=b²+bc-(r²/4)ac family is Koszul AS4. Exact r=-2 AS proof supplies the special fiber for the written finite-flat-dual/bar-complex argument. No all-closed AS claim.',
    'input_sha256': hashlib.sha256(ip.read_bytes()).hexdigest(),
    'compact_u': literal['u'], 'projection_y': '-r²/4',
    'original_P': str(s.factor(expected)),
    'candidate_open': 'r*(r³-8)*(3r³+8)!=0',
    'original_border_Pfaffians_zero': 15, 'original_cyclic_conditions_verified': 256,
    'actual_six_relation_denominators': sorted(denominators),
    'actual_r_minus_two_alignment_with_closed_AS_fiber': True,
    'closed_fiber_actual_dual_H': closed.HD,
    'closed_fiber_finite_Koszul_filtration_ideals': 9,
    'generic_AS_reason': 'See written proof: finite flat quadratic-dual open through r=-2, then each internally graded bar-complex differential has generic rank at least the exact special-fiber rank. This proves Koszul over QQ(i)(r), with no common closed Koszul open asserted.',
    'conditional_AS_member_isomorphisms': 'For any two AS members in the stated candidate open, iso iff rprime³=r³. Full graded Aut=Gm for each AS member.',
    'mu3_covariance': 'rprime=zeta²*r; normalized u_j transforms by zeta^(character_j-1)',
    'opposite_r_top_coordinate_difference': 'u9(r)-u9(-r)=5r/2 != 0',
    'old_constructed_y_family': 'Different AS class whenever new member is AS, since normalized u11=1 versus old u11=0 and fixed projection stabilizer modulo scalars is trivial.',
    'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
    'limitations': ['Closed regularity at parameters other than the proved r=-2 orbit remains unresolved.',
                    'Candidate coverage at fixed/general y, other corrections/global classification and independent audits remain open.'],
    'elapsed_seconds_including_closed_replay': time.monotonic()-closed.start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS_GENERIC_EXTRA_AS4_FINITE_PREMISES_CONDITIONAL_FULL_ISO_AUT', time.monotonic()-closed.start, flush=True)
