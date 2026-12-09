import json,sympy as s
from pathlib import Path
from itertools import combinations
u=s.Symbol('u');D=json.loads(Path('work/508_ten_relations.json').read_text());R=s.Matrix([[s.sympify(v,locals={'u':u})for v in row]for row in D['relations']]);pairs=list(combinations(range(4),2));Th=s.Matrix([[(R[j,4*a+b]-R[j,4*b+a])/2 for j in range(6)]for a,b in pairs]);Th=Th.applyfunc(s.cancel)
for I in [(0,),(1,),(2,),(3,),(0,1),(0,2),(0,3)]:
 J=tuple(k for k in range(4)if k not in I);cross=[k for k,(a,b)in enumerate(pairs)if(a in I)!=(b in I)];outside=[k for k in range(6)if k not in cross];sign=s.diag(*[1 if pairs[k][0]in I else-1 for k in cross]);A=sign*Th.extract(cross,cross);B=Th.extract(outside,cross);O=B
 for k in range(1,len(cross)):O=O.col_join((B*A**k).applyfunc(s.cancel))
 sample=O.subs(u,1);ns=sample.nullspace();print('PARTITION',I,J,'INVARIANT_DIM_SAMPLE',len(ns),flush=True)
 if ns:
  print('KERNEL',ns,flush=True)
  NN=s.Matrix.hstack(*ns);AA=NN.gauss_jordan_solve(A.subs(u,1)*NN)[0];print('RESTRICTED',AA,'EIGEN',AA.eigenvects(),flush=True)
  for eigen,mult,vecs in AA.eigenvects():
   for vec in vecs:
    vv=NN*vec;print('EIGEN_RANK_ONE',s.factor(vv[0]*vv[3]-vv[1]*vv[2]),flush=True)
  if len(ns)==1:print('EIGEN',s.simplify(A.subs(u,1)*ns[0]),flush=True)
