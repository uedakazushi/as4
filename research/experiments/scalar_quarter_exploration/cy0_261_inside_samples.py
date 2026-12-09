import sys,json,sympy as s
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
r=json.loads(Path('work/261_smooth_conic.json').read_text())[-1];B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K)
for name,sub in [('middle',{ts[4]:0,ts[6]:-s.Rational(1,2),ts[5]:0,ts[0]:0,ts[1]:0,ts[2]:2*s.I*ts[3]}),('first',{ts[4]:s.Rational(1,2),ts[6]:0,ts[5]:0}),('last',{ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,4)})]:
 C=B.subs(sub);print(name,'nullspace computing',flush=True);ns=C.nullspace();print('kernel q0',[s.factor(n[0]) for n in ns],flush=True)
 for vals in [(0,0,0,0),(1,2,3,4)]:
  F0=C.subs(dict(zip(ts[:4],vals)));print('sample',vals,'rank',F0.rank(),'U',F0[:4,:].rank(),'e0rank',F0.row_join(s.eye(10)[:,0]).rank(),flush=True)
  if F0.rank()!=6 or F0[:4,:].rank()!=4:continue
  F=(Z*F0*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)];dims,_=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print('dims',dims,flush=True)
