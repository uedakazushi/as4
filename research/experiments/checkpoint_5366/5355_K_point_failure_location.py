import sys,traceback,importlib.util,json
sys.path.insert(0,'code')
from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
from first_I_resonant_fzero_uniform_Koszul import point_quadratic,echelon,null
d=build_Szero_K_tensors('.');F=d['F'];z,o=F.zero,F.one;i=d['ii'];R=d['R']
for sign in [1,-1]:
 up=[z,o,sign*i,z]
 M=[[sum((R[4*a+b][col]*up[b]for b in range(4)),z)for a in range(4)]for col in range(6)]
 print('up',sign,'rightmu_rank',len(echelon(M,4,F)[1]),'leftnull',len(null(list(map(list,zip(*M))),6,F)),flush=True)
for chart in [0,3]:
 try:point_quadratic(F,R,chart)
 except Exception:traceback.print_exc()
