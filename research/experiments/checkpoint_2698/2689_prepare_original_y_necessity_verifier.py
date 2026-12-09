from pathlib import Path
import gzip,json,hashlib,sympy as s
slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_original_necessities'
w=json.loads(gzip.decompress(Path('work/2681_y_line_first_original_QQ_necessities.json.gz').read_bytes()));basis=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()));unit=json.loads(Path('work/2688_original_boundary_unit_coefficients.json').read_text())['coefficients'];assert len(unit)==20 and unit[18]=='-1';h=s.Symbol('h')
data={'uniform_kernel_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json','uniform_kernel_dependency_sha256':hashlib.sha256(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_bytes()).hexdigest(),'basis':basis,'extra_column_operation':[10,4,'3/4',8,'1'],'source_descriptors':w['source_descriptors'],'identities':w['witnesses'],'boundary_substitutions':{'v11':1,'v2':1,'v7':0,'v9':0},'boundary_P_z_coefficients':[str(s.sympify(co.replace('^','**')).subs(h,1))for co in unit[:15]],'scope':'All rank6 original candidates obey v11*(v2-v11)=0 and z*v11*(v7+v9)=0. If z and v11 are nonzero, normalized v11=v2=1,v7=-v9 and v9!=0. Not complete candidate coverage.'}
Path('research_inputs/'+slug+'.json.gz').write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),9,mtime=0))
t=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_x_line_squares.py').read_text().replace('x_line_squares', 'y_original_necessities').replace('{x: z, y: 0, u: 1, w: 0}', '{x: 0, y: z, u: 1, w: 0}').replace('b*b+b*c+z*a*a','b*b+b*c+z*a*c')
t=t.replace('assert T[6, :] == s.eye(12)[6, :] and T[11, :] == s.eye(12)[11, :]','''assert T[11, :] == s.eye(12)[11, :]
# The exact extra determinant-one column operation used for the sparse identities.
N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
T[:,10]=T[:,10]+s.Rational(3,4)*T[:,4]+T[:,8]
assert (DM.from_Matrix(old).convert_to(field)*DM.from_Matrix(T).convert_to(field)-DM.from_Matrix(N).convert_to(field)).is_zero_matrix
assert DM.from_Matrix(T).convert_to(field).det()==field.one
assert T[11,:]==s.eye(12)[11,:]
''')
a=t.index('counts = []');b=t.index('report = {',a)
t=t[:a]+'''counts=[]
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
for pair,co in zip(__import__('itertools').combinations(range(6,12),2),coefficients):
 answer+=polynomial(co)*native['pfaffian'](tuple(range(6))+pair).subs(constants)
assert answer==g[-1]*P.subs(constants)
print('PASS_ORIGINAL_ALL_PARAMETER_QQ_V11_NONZERO_V9_BOUNDARY_PZ_IDENTITY',flush=True)

'''+t[b:]
a=t.index('report = {')
t=t[:a]+'''report={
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
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n')
print('PASS_ORIGINAL_Y_NECESSITY_REDUCTION_AND_BOUNDARY',time.monotonic()-start,flush=True)
'''
t=t.replace('"""All-parameter x-line square necessities; exact QQ replay, no linear solve."""','"""Original all-parameter y-line necessities and boundary; exact QQ replay only."""')
Path('code/verify_'+slug+'.py').write_text(t)
