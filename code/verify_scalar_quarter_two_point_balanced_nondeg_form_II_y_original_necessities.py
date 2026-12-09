"""Original all-parameter y-line necessities and boundary; exact QQ replay only."""
import gzip
import itertools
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
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_y_original_necessities'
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
    {x: 0, y: z, u: 1, w: 0}) for c in row] for row in chart['polynomial_kernel']])
assert old[chart['compact_free_rows'], :] == s.eye(12)
a, b, c, d = Y
fresh = reconstruct_unit_kernel(
    [a*b, a*d, b*d-a*a, c*d, d*d-a*c, b*b+b*c+z*a*c], (z,), ())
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
assert T[11, :] == s.eye(12)[11, :]
# The exact extra determinant-one column operation used for the sparse identities.
N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
T[:,10]=T[:,10]+s.Rational(3,4)*T[:,4]+T[:,8]
assert (DM.from_Matrix(old).convert_to(field)*DM.from_Matrix(T).convert_to(field)-DM.from_Matrix(N).convert_to(field)).is_zero_matrix
assert DM.from_Matrix(T).convert_to(field).det()==field.one
assert T[11,:]==s.eye(12)[11,:]


native = native_pfaffians(N, (z,), ())
assert native['unit_denominator_exponents'] == [0]
ctx = native['context']
g = ctx.gens()
P = native['SS']
assert P
descriptors = literal['source_descriptors']
assert len(descriptors) == 5940
assert len(literal['identities']) == 2
counts=[]
targets=[g[11]*(g[2]-g[11]),g[-1]*g[11]*(g[7]+g[9])]
for target,identity in zip(targets,literal['identities']):
 answer=ctx.constant(0);seen=set()
 for index,co in identity:
  assert isinstance(index,int)and 0<=index<len(descriptors)and index not in seen
  seen.add(index);indices,j,power=descriptors[index]
  assert len(indices)==8 and indices==sorted(set(indices))and all(isinstance(i,int)and 0<=i<12 for i in indices)
  assert isinstance(j,int)and 0<=j<12 and isinstance(power,int)and 0<=power<=2
  coefficient=fmpq(co);assert coefficient
  answer+=coefficient*native['pfaffian'](tuple(indices))*g[j]*g[-1]**power
 assert answer==P*target
 counts.append(len(seen));print('PASS_ORIGINAL_ALL_PARAMETER_QQ_Y_NECESSITY',str(target),len(seen),flush=True)

# A separate original boundary identity has no auxiliary inverse or CAS dependency:
# sum b_ij * Pf_8(boundary) = z*P(boundary).
constants=literal['boundary_substitutions'];assert constants=={'v11':1,'v2':1,'v7':0,'v9':0}
variables=s.symbols('v:12',real=True)+(z,);localvars={str(x):x for x in variables}
def polynomial(expr):
 pp=s.Poly(s.sympify(expr,locals=localvars),*variables,domain=s.QQ)
 return ctx.from_dict({mon:fmpq(str(co))for mon,co in pp.terms()})
coefficients=literal['boundary_P_z_coefficients'];assert len(coefficients)==15
answer=ctx.constant(0)
for pair,co in zip(itertools.combinations(range(6,12),2),coefficients):
 answer+=polynomial(co)*native['pfaffian'](tuple(range(6))+pair).subs(constants)
assert answer==g[-1]*P.subs(constants)
print('PASS_ORIGINAL_ALL_PARAMETER_QQ_V11_NONZERO_V9_BOUNDARY_PZ_IDENTITY',flush=True)

report={
 'status':'PASS_ORIGINAL_ALL_PARAMETER_Y_NECESSITIES_AND_V11_NONZERO_BOUNDARY_EXCLUDED',
 'scope':literal['scope'],
 'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'uniform_full_constraint_rank':54,'uniform_kernel_dimension':12,
 'polynomial_change_determinant':'1','original_compact_u11_equals_new_v11':True,
 'identities':['P*v11*(v2-v11) = sum QQconstant*originalPf8*v_j*z^k','P*z*v11*(v7+v9) = sum QQconstant*originalPf8*v_j*z^k','On v11=v2=1,v7=v9=0: z*P = sum b_ij*originalSSborderPf8'],
 'nonzero_witness_terms':counts,'source_parameter_powers':[0,1,2],
 'inverted_parameters_for_two_identities':[],'boundary_argument_units':['P','z','v11 for projective normalization'],
 'consequence':'On z*v11*P!=0 normalize v11=v2=1, v7=-v9 and necessarily v9!=0.',
 'CAS_required_for_replay':False,'finite_field_required_for_replay':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Remaining chart equations, the v11=0 chart, AS candidate completeness and global classification are open.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_ORIGINAL_Y_NECESSITY_REDUCTION_AND_BOUNDARY',time.monotonic()-start,flush=True)
