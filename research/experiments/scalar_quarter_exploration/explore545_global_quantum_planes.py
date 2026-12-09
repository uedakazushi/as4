import json,sympy as s
from pathlib import Path
from itertools import combinations
u=s.Symbol('u');D=json.loads(Path('work/508_ten_relations.json').read_text());R=s.Matrix([[s.sympify(v,locals={'u':u})for v in row]for row in D['relations']]);pairs=list(combinations(range(4),2));Th=s.Matrix([[(R[j,4*a+b]-R[j,4*b+a])/2 for j in range(6)]for a,b in pairs]);Th=Th.applyfunc(s.cancel)
for I in [(0,),(1,),(2,),(3,),(0,1),(0,2),(0,3)]:
 J=tuple(k for k in range(4)if k not in I);cross=[k for k,(a,b)in enumerate(pairs)if(a in I)!=(b in I)];outside=[k for k in range(6)if k not in cross];sign=s.diag(*[1 if pairs[k][0]in I else-1 for k in cross]);A=sign*Th.extract(cross,cross);B=Th.extract(outside,cross);O=B
 for k in range(1,len(cross)):O=O.col_join((B*A**k).applyfunc(s.cancel))
 print('PARTITION',I,J,flush=True)
 if len(cross)==3:
  print('BDET',s.factor(B.det()),flush=True);continue
 NS=B.nullspace();print('B_NULL',NS,flush=True)
 if len(NS)==2:
  NN=s.Matrix.hstack(*NS);print('INVARIANT',all(s.cancel(q)==0 for q in B*A*NN),flush=True)
  if all(s.cancel(q)==0 for q in B*A*NN):
   AA=NN.gauss_jordan_solve(A*NN)[0].applyfunc(s.factor);print('AA',AA,'CP',s.factor(AA.charpoly().as_expr()),flush=True)
   for val in [s.I/2,-s.I/2]:
    vs=(AA-val*s.eye(2)).nullspace()
    for v0 in vs:
     vv=(NN*v0).applyfunc(s.factor);print('EIGEN',val,'VECTOR',vv.T,'DET',s.factor(vv[0]*vv[3]-vv[1]*vv[2]),flush=True)
 else:
  print('O_RANK',O.rank(),flush=True)
