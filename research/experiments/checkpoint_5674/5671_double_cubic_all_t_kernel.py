from pathlib import Path
import sys,json,sympy as S,time
sys.path.insert(0,'code')
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
def fresh_double_sample_curve_kernel(root):
 d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());a,b,c,dd=Y;t=S.Symbol('t',real=True);x,y=S.symbols('x y');m=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*b+c*c+5*a*a+S.Rational(17,4)*a*c+t*b*c],(t,),());assert m['uniform_constraint_rank']==54 and m['kernel'].cols==12
 N=S.Matrix([[S.sympify(v.replace('^','**')).subs({x:5,y:S.Rational(17,4),S.Symbol('t'):t})for v in row]for row in d['global_kernel_numerator']]);assert (m['kernel']*N[m['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12);assert N[d['compact_free_rows'],:]==S.eye(12)
 return {'all_t_full_kernel_dimension':12,'constant_unit_pivots':54,'global_N_is_full_kernel_at_every_t':True,'free_rows':m['free_rows'],'pivot_columns':m['unit_pivot_columns']}

st=time.monotonic();r=fresh_double_sample_curve_kernel('.');print(r,'seconds',time.monotonic()-st,flush=True);Path('work/5671_double_cubic_all_t_kernel.json').write_text(json.dumps(r,indent=2)+'\n')
