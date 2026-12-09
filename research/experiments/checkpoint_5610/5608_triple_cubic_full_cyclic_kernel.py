from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
import sympy as S
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
st=time.monotonic();a,b,c,d=Y;t=S.Symbol('t',real=True);x,y=S.symbols('x y');q=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+3*a*a+3*a*c+t*b*c];m=reconstruct_unit_kernel(q,(t,),());print('FULL_UNIFORM_KERNEL_RANK',m['uniform_constraint_rank'],'DIM',m['kernel'].cols,time.monotonic()-st,flush=True)
lit=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));N=S.Matrix([[S.sympify(v.replace('^','**')).subs({x:3,y:3,S.Symbol('t'):t})for v in row]for row in lit['global_kernel_numerator']]);assert (m['kernel']*N[m['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12);assert N[lit['compact_free_rows'],:]==S.eye(12)
Path('work/5608_triple_cubic_full_cyclic_kernel.json').write_text(json.dumps({'status':'PASS_FRESH_ALL_CLOSED_TRIPLE_COEFFICIENT_CYCLIC_KERNEL_CONSTANT_UNIT_PIVOTS_AND_GLOBAL_N_COMPLETE','rank':m['uniform_constraint_rank'],'dimension':m['kernel'].cols,'free_rows':m['free_rows'],'unit_pivot_columns':m['unit_pivot_columns'],'global_N_same_full_kernel':True,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_ALL_CLOSED_TRIPLE_FULL_N_KERNEL',time.monotonic()-st,flush=True)
