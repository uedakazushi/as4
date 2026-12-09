import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
t=s.Symbol('t',real=True);data=json.load(open('work/2133_unbalanced_double_main_compact.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in data['kernel']]);pre=prepare_schur({'kernel':N,'parameters':(t,),'inverted_parameters':()})
try:r=global_unit_chart(pre,'curve_v11zero_global_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_V11_ZERO_GLOBAL_QQ_UNIT_PASS',coordinate_substitutions={11:0},timeout=45);print('GLOBAL_ALL_t_v11_NONZERO',flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(r,flush=True)
Path('work/2177_curve_z_zero_global.json').write_text(json.dumps(r,indent=2)+'\n')
