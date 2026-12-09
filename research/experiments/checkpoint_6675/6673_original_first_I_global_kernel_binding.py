"""Uniform original cyclic kernel, with no coefficient parameter inverted."""
from pathlib import Path
import hashlib,json,sys,time
import sympy as S
sys.path.insert(0,'code')
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
started=time.monotonic();a,b,c,d=Y;x,y,t=S.symbols('x y t',real=True)
path=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');family=json.load(open(path))
model=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+x*a*a+y*a*c+t*b*c],(x,y,t),())
assert model['uniform_constraint_rank']==54 and model['kernel'].cols==12 and not model['inverted_parameters']
N=S.Matrix([[S.sympify(v.replace('^','**'),locals={'x':x,'y':y,'t':t})for v in row]for row in family['global_kernel_numerator']])
assert (model['kernel']*N[model['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12)
assert N[family['compact_free_rows'],:]==S.eye(12)
r={'status':'PASS_ORIGINAL_FIRST_I_GLOBAL_N_FULL_CYCLIC_KERNEL_ALL_X_Y_T_WITH_54_QQ_UNIT_PIVOTS','family_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'uniform_constraint_rank':54,'kernel_dimension':12,'inverted_coefficient_parameters':[],'all66by12_basis_components_match':True,'N_compact_free_block_identity_all_parameters':True,'original_right_and_left_cyclic_constraints_both_verified':True,'pivot_columns':model['unit_pivot_columns'],'free_rows':model['free_rows'],'seconds':time.monotonic()-started,'scope':'Full kernel only, no rank6 or AS assertion. Covers x=0/y=0 and all H coefficient points.'}
Path('work/6673_original_first_I_global_kernel_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
