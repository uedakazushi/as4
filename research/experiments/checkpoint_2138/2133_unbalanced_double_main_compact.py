import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
a,b,c,d=Y;t=s.Symbol('t',real=True);old=json.load(open('work/2132_unbalanced_double_main_uniform.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in old['kernel']]);fixed=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+a*c]);free=fixed['free_rows'];K=s.QQ.frac_field(t);M=DM.from_Matrix(N[free,:]).convert_to(K);det=s.factor(M.det().as_expr());print('DOUBLE_MAIN_COMPACT_MINOR',free,det,flush=True)
if det.is_number and det:
 N=(N*M.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12);print('DOUBLE_MAIN_COMPACT_MAXDEG',max(s.Poly(co,t).degree() for co in N if co),flush=True);rec={'kernel':N.tolist(),'free_rows':free,'minor':str(det)};Path('work/2133_unbalanced_double_main_compact.json').write_text(json.dumps(rec,indent=2,default=str)+'\n')
 pre=prepare_schur({'kernel':N,'parameters':(t,),'inverted_parameters':()})
 try:r=global_unit_chart(pre,'unbalanced_double_main_global_Schur_QQ','scalar_quarter_Kronecker_samples_discovery','UNBALANCED_DOUBLE_MAIN_GLOBAL_QQ_UNIT_PASS',timeout=50);print('DOUBLE_MAIN_ALL_t_QQ_UNIT',flush=True)
 except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-500:]};print(r,flush=True)
 Path('work/2133_unbalanced_double_main_CAS.json').write_text(json.dumps(r,indent=2)+'\n')
