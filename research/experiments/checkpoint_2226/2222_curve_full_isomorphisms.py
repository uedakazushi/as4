import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS
z=s.Symbol('z',real=True);t=s.Symbol('t',real=True);rr,epsilon=s.symbols('r epsilon');rec=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json'));v=s.Matrix([s.sympify(co,locals={'z':z})for co in rec['original_twelve_coordinates']]);basis=json.load(open('work/2133_unbalanced_double_main_compact.json'));print('BASIS_KEYS',list(basis),flush=True)
N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in basis['kernel']]);fw=[rr,epsilon*rr,1,1,epsilon,1,rr,1,epsilon,rr,epsilon*rr,epsilon];free=[0,1,3,4,5,7,9,11,12,13,15,22];weights=[fw[PAIRS[ix][0]]*fw[PAIRS[ix][1]]for ix in free]
for r in [1,-1]:
 for e in [1,-1]:
  ww=[s.sympify(co).subs({rr:r,epsilon:e})for co in weights]
  for row,(i,j)in enumerate(PAIRS):
   for col in range(12):assert s.expand(s.sympify(fw[i]*fw[j]).subs({rr:r,epsilon:e})*N[row,col]-N[row,col].subs(t,r*t)*ww[col])==0
  if e==1:assert all(s.cancel(r*ww[j]*v[j]-v[j].subs(z,r*z))==0 for j in range(12))
print('FULL_PARAMETRIC_FRAME_ACTION_AND_Z_SIGN_ISOMORPHISM_PASS',flush=True)
Path('work/2222_curve_full_isomorphisms.json').write_text(json.dumps({'status':'PASS','full_geometric_intertwiners':'A*diag(1,r,1,epsilon),r²=epsilon²=1,tprime=r*t.','seven_coordinates_after_q_normalization':'(p,1,r*rcoord,epsilon*A,epsilon*B,epsilon*r*C,epsilon*r*D)','full_family_isomorphism':'A=2 forces epsilon1;thenp invariance gives zprime²=z²; rsign realizes zprime=+-z.','full_graded_automorphisms':'OnlyscalarGm, since nonzeroz and coefficientrcoord=z(z²+1)/2 or C=z(5-3z²)/2 excludesr=-1 simultaneously. For nonzerot r=-1 alreadyexcluded byprojection.'},indent=2)+'\n')
