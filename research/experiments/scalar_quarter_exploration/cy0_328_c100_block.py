import json,sympy as s
from pathlib import Path
from itertools import combinations
xx=s.symbols('xi:10');F=s.Matrix(json.loads(Path('work/328_c100_F.json').read_text()));sub={xx[j]:0 for j in [2,6,9]};FF=F.subs(sub).applyfunc(s.expand);B=FF[[2,8,11,14],[0,2,4,7,8]]
for cols in combinations(range(5),4):print(cols,s.factor(B[:,cols].det()))
print('H');rec=json.loads(Path('work/327_N3_c_100_pf.json').read_text());print([s.factor(s.sympify(v).subs(sub))for v in rec['H']]);print('matrix',B)
