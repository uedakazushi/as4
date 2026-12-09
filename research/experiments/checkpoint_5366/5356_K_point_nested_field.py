from pathlib import Path
import sys,inspect,types,time,json
sys.path.insert(0,'code')
from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_resonant_fzero_uniform_Koszul import point_quadratic
class NestedQuadraticField(NativeQuadraticFunctionField):
 def __call__(self,value):
  if isinstance(value,NativeQuadraticFraction):
   if value.F is self:return value
   if value.F is self.base:return NativeQuadraticFraction(self,value,self.base.zero)
  return super().__call__(value)
globals2=dict(point_quadratic.__globals__);globals2['NativeQuadraticFunctionField']=NestedQuadraticField
point=types.FunctionType(point_quadratic.__code__,globals2)
st=time.monotonic();d=build_Szero_K_tensors('.');F=d['F'];R=d['R']
for chart in [0,3]:
 try:
  Q,psi,up,um=point(F,R,chart);print('POINT_PASS',chart,'nested',Q is not F,'disc',str(Q.square)if Q is not F else None,'time',time.monotonic()-st,flush=True)
  Path('work/5356_K_point_nested_field.json').write_text(json.dumps({'chart':chart,'disc':str(Q.square)if Q is not F else None,'psi':[str(v)for v in psi],'up':[str(v)for v in up],'um':[str(v)for v in um]},indent=2)+'\n');break
 except Exception as exc:
  import traceback;traceback.print_exc()
else:raise AssertionError('NO_POINT')
