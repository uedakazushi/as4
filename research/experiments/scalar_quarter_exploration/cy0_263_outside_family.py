import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
from itertools import combinations
r=json.loads(Path('work/261_smooth_conic.json').read_text())[0];B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');e=s.symbols('e');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K)
reports=[]
for name,sub in [('nonisotropic',{ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:0,ts[5]:-s.Rational(1,2)-e,ts[6]:0}),('isotropic',{ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:-s.Rational(1,4),ts[5]:-e,ts[6]:0})]:
 C=B.subs(sub);F=(Z*C*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());Rn=R.T.rref()[0].T.applyfunc(s.factor);print(name,'R',Rn.T.tolist(),flush=True)
 pol=[s.factor(pf(C.extract(I,I))) for I in combinations(range(10),6)];print('pf6gcd',s.factor(s.gcd_list([p for p in pol if p])),flush=True)
 mm=[s.factor(C.extract(range(4),J).det()) for J in combinations(range(10),4)];print('U4gcd',s.factor(s.gcd_list([p for p in mm if p])),flush=True)
 reports.append({'case':name,'substitution':str(sub),'relations':[[str(v) for v in row] for row in Rn.T.tolist()],'pf6_gcd':str(s.factor(s.gcd_list([p for p in pol if p]))),'U4_gcd':str(s.factor(s.gcd_list([p for p in mm if p])))})
Path('work/263_outside_family.json').write_text(json.dumps(reports,indent=2)+'\n')
