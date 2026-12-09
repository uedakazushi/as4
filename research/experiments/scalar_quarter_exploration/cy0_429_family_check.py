import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/427_opposite_family.json').read_text());m=s.symbols('m',nonzero=True);u=-(1-s.I)*(m+s.I/m);v=(1+s.I)*(m-s.I/m)/2
Th=s.Matrix([[s.factor(s.sympify(e).subs({'u':u,'v':v}))for e in row]for row in D['theta']]);print('THETA',Th,flush=True)
for x,h in[(Th[0,0],Th[4,0]),(Th[1,1],Th[5,1])]:print('ORE',s.factor(h/(s.Rational(1,2)-x)),flush=True)
q=s.factor(-(s.Rational(1,2)-Th[3,3])/(s.Rational(1,2)+Th[3,3]));print('Q',q,flush=True)
