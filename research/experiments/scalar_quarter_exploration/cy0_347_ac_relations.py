import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K
j=json.loads(Path('work/343_one_AG_edim2_pf.json').read_text());a,b,c,d=Y;z=s.symbols('xi:10');k=s.Symbol('k');sub={z[i]:0 for i in [3,4,6,7,8]};sub[z[2]]=k;sub[z[9]]=1
Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in j['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(j['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand)
print('H',[s.factor(s.sympify(h).subs(sub,simultaneous=True))for h in j['H']])
print('rank generic',F.rank());R=F.T.rref()[0]
for row in R.tolist():
 if any(row): print([(i,s.factor(v))for i,v in enumerate(row)if v])
Path('work/347_ac_F.json').write_text(json.dumps({'F':list(map(lambda row:list(map(str,row)),F.tolist())),'sub':{str(key):str(v)for key,v in sub.items()}}))
