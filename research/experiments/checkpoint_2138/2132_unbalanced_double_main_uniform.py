import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_native_pfaffians import native_pfaffians
a,b,c,d=Y;t=s.Symbol('t',real=True)
try:
 data=reconstruct_unit_kernel([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+t*a*b+a*c],(t,),());print('DOUBLE_MAIN_UNIFORM_KERNEL',data['kernel'].cols,flush=True);native=native_pfaffians(data['kernel'],(t,),());print('DOUBLE_MAIN_UNIFORM_P',native['SS'],flush=True);rec={'status':'UNIFORM_KERNEL_PASS','dimension':data['kernel'].cols,'kernel':list(map(list,data['kernel'].tolist())),'P':str(native['SS'])}
except Exception as error:rec={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-500:]};print(rec,flush=True)
Path('work/2132_unbalanced_double_main_uniform.json').write_text(json.dumps(rec,indent=2,default=str)+'\n')
