from pathlib import Path
exec(compile(Path('work/4648_diagonal_quadratic_collision_candidates.py').read_text().split('# Permit confluent')[0],'critical_original_setup','exec'))
import inspect,traceback
up=[z,o,F(B(ii)),z];um=[z,o,-F(B(ii)),z];mu=[[sum((R[4*i+j][col]*up[j] for j in range(4)),z) for i in range(4)] for col in range(6)];rank=len(echelon(mu,4,F)[0]);left=null(list(map(list,zip(*mu))),6,F);print('NIL_POINT_CONTRACTION_RANK',rank,'LEFTANN',len(left),flush=True)
func=inspect.getsource(point_quadratic);func=func.replace('Q=NativeQuadraticFunctionField(F,b*b-4*c);assert Q.square\n q=(-Q(b)+Q.generator)/2', 'D=b*b-4*c;Q=NativeQuadraticFunctionField(F,D) if D else F\n q=(-Q(b)+Q.generator)/2 if D else -b/2');exec(compile(func,'probe_point_quadratic','exec'))
for chart in [0,3]:
 try:point_quadratic(F,R,chart);print('POINT_QUADRATIC_OK',chart,flush=True)
 except Exception:traceback.print_exc()
