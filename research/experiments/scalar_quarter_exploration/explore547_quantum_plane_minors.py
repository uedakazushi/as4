import json,sympy as s
from pathlib import Path
from itertools import combinations
u=s.Symbol('u');D=json.loads(Path('work/508_ten_relations.json').read_text());R=s.Matrix([[s.sympify(v,locals={'u':u})for v in row]for row in D['relations']]);pairs=list(combinations(range(4),2));Th=s.Matrix([[(R[j,4*a+b]-R[j,4*b+a])/2 for j in range(6)]for a,b in pairs]);Th=Th.applyfunc(s.cancel)
for I in [(0,),(1,),(2,),(3,),(0,1),(0,2),(0,3)]:
 J=tuple(k for k in range(4)if k not in I);cross=[k for k,(a,b)in enumerate(pairs)if(a in I)!=(b in I)];outside=[k for k in range(6)if k not in cross];sign=s.diag(*[1 if pairs[k][0]in I else-1 for k in cross]);A=sign*Th.extract(cross,cross);B=Th.extract(outside,cross);O=B
 for k in range(1,len(cross)):O=O.col_join((B*A**k).applyfunc(s.cancel))
 sample=O.subs(u,1);ns=sample.nullspace()
 if not ns:
  rr=sample.T.rref()[1];print('PARTITION',I,'ROWS',rr,'MINOR',s.factor(O[list(rr),:].det()),flush=True)
 else:
  rr=B.subs(u,1).T.rref()[1];cc=B.subs(u,1)[list(rr),:].rref()[1];print('PARTITION',I,'B_ROWS',rr,'B_COLS',cc,'B_MINOR',s.factor(B[list(rr),list(cc)].det()),flush=True)
