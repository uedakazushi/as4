from pathlib import Path
import sys,json,time,sympy as S
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
st=time.monotonic();a,b,c,d=Y;R=reconstruct([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+2*a*a],bordered=False);print('FIXED_X2_FULL_CYCLIC_KERNEL',R['constraint_rank'],R['kernel'].cols,flush=True);D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());x,y,t=S.symbols('x y t');N=S.Matrix([[S.sympify(v).subs({x:2,y:0,t:0})for v in row]for row in D['global_kernel_numerator']]);assert R['kernel'].cols==12 and N.rank()==12 and R['kernel'].row_join(N).rank()==12
Path('work/3805_x2_full_cyclic_kernel.json').write_text(json.dumps({'status':'EXACT_FIXED_X2_FULL_CYCLIC_KERNEL_EQUALS_GLOBAL_N','constraint_rank':R['constraint_rank'],'kernel_dimension':R['kernel'].cols,'same_global_N_span':True,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_FIXED_X2_KERNEL_ALL_CANDIDATES_NOT_YET_CLASSIFIED',time.monotonic()-st,flush=True)
