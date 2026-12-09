import sys,json
from itertools import product,permutations
import sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda010');v=D['symbols'];C=D['matrix'].subs({a:{0:4,1:1,2:1,3:6,4:-2,5:-1,6:-1,7:-2,9:3,10:-s.Rational(1,2),11:4,12:-s.Rational(3,2),13:1,14:1}.get(j,0)for j,a in enumerate(v)});SS=C[:6,:6];print('SSDET',SS.det(),flush=True);print('SCHUR',(C[6:,6:]-C[6:,:6]*SS.inv()*C[:6,6:]),flush=True);R=D['frame']*C[:,:6];M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));rank=DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).rank();print('CUBIC_RANK',rank,'A3',64-rank,flush=True)
print('WEIGHTS',[D['weights'][j]for j in(5,10)],flush=True)
if rank==44:
 for order in permutations(range(4)):
  leads=[ww for ww in product(range(4),repeat=2)if order.index(ww[0])>order.index(ww[1])];rows=[4*a+b for a,b in leads];A=R[rows,:]
  if A.det()==0:continue
  G=(R*A.inv()).applyfunc(s.expand);key=lambda ww:tuple(order.index(a)for a in ww);rules={ww:{word:-G[4*word[0]+word[1],j]for word in product(range(4),repeat=2)if word!=ww and G[4*word[0]+word[1],j]!=0}for j,ww in enumerate(leads)}
  if not all(key(word)<key(lm)for lm,rr in rules.items()for word in rr):continue
  print('TRIANGULAR_ORDER',order,'RULES',rules,flush=True)
