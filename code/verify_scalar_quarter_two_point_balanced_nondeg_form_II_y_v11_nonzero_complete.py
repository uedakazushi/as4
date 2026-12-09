"""Complete nonzero-u11 original candidate chart, by exact polynomial identities."""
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
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_nonzero_complete'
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
assert len(literal['identities'])==46
counts=[]
targets=[ctx.from_dict({tuple(mon):fmpq(co)for mon,co in terms})for terms in literal['quadrics']];assert len(targets)==46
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

# Exact original-source lifts of all defining normal-form equations after u11=1.
from flint import fmpq_mpoly_ctx
extctx=fmpq_mpoly_ctx.get(tuple(map(str,variables))+('h',),ordering='lex');eh=extctx.gens()[-1]
def embed(p):return extctx.from_dict({tuple(mon)+(0,):co for mon,co in p.to_dict().items()})
chart_sources=[embed(q.subs({'v11':1}))for q in targets]+[embed(native['pfaffian'](tuple(range(6))+pair).subs({'v11':1}))for pair in itertools.combinations(range(6,12),2)]+[eh*embed(g[-1]*P.subs({'v11':1}))-1,extctx.constant(0),extctx.constant(0)]
assert len(chart_sources)==literal['normalized_chart_source_count']==64
h=s.Symbol('h');ev=variables+(h,);localext={str(x):x for x in ev}
def extpoly(expr):
 p=s.Poly(s.sympify(expr.replace('^','**'),locals=localext),*ev,domain=s.QQ)
 return extctx.from_dict({mon:fmpq(str(co))for mon,co in p.terms()})
normal=[s.sympify(co,locals=localvars)for co in literal['normalized_chart_targets']];assert len(normal)==11
answers=[extctx.constant(0)for unused in normal];seen=set()
for j,i,co in literal['normalized_chart_target_terms']:
 assert 0<=j<11 and 0<=i<64 and (j,i)not in seen;seen.add((j,i));answers[j]+=extpoly(co)*chart_sources[i]
assert all(answer==extpoly(str(target))for answer,target in zip(answers,normal))
print('PASS_ELEVEN_ORIGINAL_NORMAL_FORM_TARGET_LIFTS',len(seen),flush=True)

# Triangular recovery has only rational constants and powers of the declared unit z.
vsyms=variables[:12];parameter=s.Symbol('r',real=True);solved={vsyms[11]:s.Integer(1),vsyms[9]:parameter}
order=[(0,2,1),(1,7,1),(9,8,2*z*z),(2,4,2),(5,10,z),(7,1,1),(3,5,1),(4,6,4*z),(6,3,z),(10,0,7)]
for target_index,j,expected_pivot in order:
 expression=s.cancel(normal[target_index].subs(solved));pol=s.Poly(expression,vsyms[j]);assert pol.degree()==1 and s.cancel(pol.nth(1)-expected_pivot)==0
 value=s.cancel(-pol.nth(0)/pol.nth(1));assert value.free_symbols<={z,parameter};solved[vsyms[j]]=value
assert s.cancel(normal[8].subs(solved)-(parameter**2+4*z))==0
zz=-parameter**2/4;vf=s.Matrix([s.cancel(solved[v].subs(z,zz))for v in vsyms])
family_path=ROOT/literal['family_input'];assert hashlib.sha256(family_path.read_bytes()).hexdigest()==literal['family_input_sha256'];family=json.loads(family_path.read_text());uu=s.Matrix([s.sympify(co,locals={'r':parameter})for co in family['u']])
assert (T.subs(z,zz)*vf-uu).applyfunc(s.cancel)==s.zeros(12,1)
# Evaluate the original P, without replacing it by the conjectured formula.
rf=s.QQ.frac_field(parameter);values=[rf.from_sympy(co)for co in vf]+[rf.from_sympy(zz)];actual=rf.zero
for mon,co in P.to_dict().items():
 term=rf.from_sympy(s.Rational(str(co)))
 for value,power in zip(values,mon):term*=value**int(power)
 actual+=term
assert actual==rf.from_sympy(-(parameter**3-8)**4*(3*parameter**3+8)/(32*parameter**9))
print('PASS_COMPLETE_V11_NONZERO_ORIGINAL_CANDIDATE_RECOVERY',flush=True)

report={
 'status':'PASS_COMPLETE_V11_NONZERO_ORIGINAL_CANDIDATE_CHART',
 'scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'uniform_full_constraint_rank':54,'uniform_kernel_dimension':12,'polynomial_change_determinant':'1',
 'original_compact_u11_equals_new_v11':True,'exact_original_P_times_quadrics':46,'nonzero_original_Pf_witness_terms':counts,
 'exact_normalized_chart_target_identities':11,'nonzero_chart_lift_terms':len(seen),
 'triangular_pivots':[str(item[2])for item in order],'parameter_relation':'r²+4z=0',
 'original_P_on_unique_recovered_normal_form':'-(r³-8)^4*(3r³+8)/(32r9)',
 'sufficiency':'Recovered normal form equals all twelve original compact coordinates of B_r; the independently proved all-closed AS4 theorem covers exactly its P-unit open.',
 'complete_AS_chart_isomorphisms':'rprime³=r³; Aut_gr=Gm, inherited from the all-closed B_r theorem.',
 'CAS_required_for_replay':False,'finite_field_required_for_replay':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['The original u11=0 chart, other corrections and global classification are not included.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_COMPLETE_V11_NONZERO_CHART',time.monotonic()-start,flush=True)
