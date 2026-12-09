import json,sympy as s
from pathlib import Path
x,y,z=s.symbols('x y z');F=s.Matrix(json.loads(Path('work/328_component5_hilbert.json').read_text())['F']);F0=F.subs({x:0,y:0,z:0});cols=list(F0.rref()[1]);rows=list(F0[:,cols].T.rref()[1]);B=F[rows,cols];print('ROWS',rows,'COLS',cols,'DET',s.factor(B.det()));R=(F[:,cols]*B.inv()).applyfunc(s.cancel).applyfunc(s.expand);assert(R*F[rows,:]-F).applyfunc(s.expand)==s.zeros(16,11)
for j in range(6):print('REL',j,[(str('abcd'[k//4])+str('abcd'[k%4]),str(s.factor(v)))for k,v in enumerate(R[:,j])if v!=0])
Path('work/328_hilbert_relations.json').write_text(json.dumps({'rows':rows,'cols':cols,'det':str(s.factor(B.det())),'R':[[str(v)for v in row]for row in R.tolist()]},indent=2)+'\n')
