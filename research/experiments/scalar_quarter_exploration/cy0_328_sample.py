import json,sympy as s
from pathlib import Path
xx=s.symbols('xi:10');F=s.Matrix(json.loads(Path('work/328_c100_F.json').read_text()));rec=json.loads(Path('work/327_N3_c_100_pf.json').read_text());pt=dict.fromkeys(xx,0);pt.update({xx[3]:-1,xx[4]:1,xx[7]:1});print('PF_NONZERO',[v for v in rec['pfaffians']if s.sympify(v).subs(pt)!=0]);FF=F.subs(pt);R=FF.T.rref()[0];print('RELATIONS');
for j in range(6):print([(str('abcd'[k//4])+str('abcd'[k%4]),str(s.expand(v)))for k,v in enumerate(R[j,:])if v!=0])
