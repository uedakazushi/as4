import json,sys,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from functools import reduce
def dm(M):return DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I)
def rank(M):return len(dm(M).rref()[1])
a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);out=[]
for j in json.load(open('work/289_edge_samples.json')):
 if j['A3']!=20:continue
 start=time.monotonic();B=s.Matrix(j['B']);piv=list(dm(B).rref()[1]);R=Z*B[:,piv];M=s.Matrix.hstack(*[s.kronecker_product(s.eye(4**k),R,s.eye(4**(2-k)))for k in range(3)]);a4=256-rank(M);dims=[1,4,6];W=R
 for n in range(3,6):
  L=s.kronecker_product(s.eye(4),W);Rt=s.kronecker_product(W,s.eye(4));N=dm(L.row_join(-Rt)).nullspace().to_Matrix().T;W=L*N[:L.cols,:];assert rank(W)==W.cols;dims.append(W.cols)
  if not W.cols:break
 print(j['case'],'A4',a4,'E',dims,'seconds',time.monotonic()-start,flush=True);out.append({'case':j['case'],'A4':a4,'quadratic_dual_dimensions':dims});Path('work/289_edge_hilbert.json').write_text(json.dumps(out,indent=2)+'\n')
