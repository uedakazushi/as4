from pathlib import Path
import sys,time,json,sympy as S
sys.path.insert(0,'code')
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
st=time.monotonic();a,b,c,d=Y;x,y,t=S.symbols('x y t',real=True);R=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+x*a*a+y*a*c+t*b*c],(x,y,t),());print('FIRSTI_GLOBAL_CONSTANT_PIVOT_FULL_KERNEL',R['uniform_constraint_rank'],len(R['free_rows']),time.monotonic()-st,flush=True);D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());N=S.Matrix([[S.sympify(co,locals={'x':x,'y':y,'t':t})for co in row]for row in D['global_kernel_numerator']]);assert R['uniform_constraint_rank']==54 and R['kernel'].cols==12;assert(R['kernel']*N[R['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12)
Path('work/3820_firstI_global_full_kernel.json').write_text(json.dumps({'status':'PASS_FIRSTI_GLOBAL_ALL_CLOSED_KERNEL_RANK54_DIM12_CONSTANT_PIVOTS','rank':54,'dimension':12,'parameters':['x','y','t'],'inverted_parameters':[],'pivot_columns':R['unit_pivot_columns'],'free_rows':R['free_rows'],'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_ALL_CLOSED_FIRSTI_COMPLETE_KERNEL_NO_PARAMETER_EXCEPTIONS',time.monotonic()-st,flush=True)
