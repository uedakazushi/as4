import json,sympy as s
from pathlib import Path
r=json.loads(Path('work/259_quarter_factor.json').read_text());B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:10');P=[1,2,3,7,8,9];Q=[0,4,5,6];pivot=B.extract(P,P);S=(B.extract(Q,Q)-B.extract(Q,P)*pivot.inv()*B.extract(P,Q)).applyfunc(s.factor)
print('detpivot',s.factor(pivot.det()),'S',S,flush=True)
G=s.groebner([s.fraction(v)[0] for v in S if v],*ts[:-1],domain=s.QQ_I.frac_field(ts[-1]));print('G',G,flush=True)
# Actual U image has rank4 iff first4 rows independent; with Schur0, check reduction.
for i in range(4):print('row',i,[s.factor(v) for v in B.extract([i],P)],flush=True)
Path('work/259_factor_schur.json').write_text(json.dumps({'pivot':P,'complement':Q,'determinant':str(s.factor(pivot.det())),'Schur':[[str(v) for v in row] for row in S.tolist()],'Groebner':str(G)},indent=2)+'\n')
