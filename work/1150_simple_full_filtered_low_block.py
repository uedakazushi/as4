import sys;sys.path.insert(0,'code')
import sympy as s
from functools import lru_cache
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_full');v=D['symbols'];C=D['matrix'];X=[0,1,2,6,7,9];Y=[3,4,8,10,11];Z=[5];A=C.extract(X,X)
@lru_cache(None)
def pf(ids):
 if not ids:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*A[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))))
print('LOW_MATRIX',A,flush=True);print('LOW_PFAFFIAN',s.factor(pf(tuple(range(6)))),flush=True);print('LOW_DET',s.factor(A.det()),flush=True)
