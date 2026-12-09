import sys,inspect,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
import scalar_quarter_parametric_unit_kernel as mod
from scalar_quarter_fixed_projection_kernel import Y
src=inspect.getsource(mod.reconstruct_unit_kernel);src=src.replace("assert not any(rows[len(pivots):]),'Nonunit residual pivots require a separate parameter chart.'", "\n    residual=[row for row in rows[len(pivots):]if row]\n    if residual:\n        coeffs=[co.as_expr()for row in residual for co in row.values()]\n        print('RESIDUAL_RANK',len(pivots),'ROWS',len(residual),'COEFFS',len(coeffs),'GCD',s.factor(s.gcd_list(coeffs)),flush=True)\n        print('FIRST_RESIDUAL',[(col,str(s.factor(co.as_expr())))for col,co in residual[0].items()],flush=True)\n        Path('work/2230_balanced_nondeg_residual_pivots.json').write_text(json.dumps({'unit_rank':len(pivots),'residual':[{str(j):str(co.as_expr())for j,co in row.items()}for row in residual]},indent=2)+'\\n')\n        raise AssertionError('Recordednonunitresidual')")
ns=mod.__dict__.copy();ns.update({'Path':Path,'json':json});exec(src,ns);a,b,c,d=Y;x,y,u,w=s.symbols('x y u w',real=True)
try:ns['reconstruct_unit_kernel']([a*b,a*d,b*d-a*a,c*d,d*d-a*c,x*a*a+y*a*c+u*b*b+b*c+w*c*c],(x,y,u,w),())
except AssertionError as er:print(str(er),flush=True)
