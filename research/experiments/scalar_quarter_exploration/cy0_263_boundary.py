import sys,json,sympy as s
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
r=json.loads(Path('work/261_smooth_conic.json').read_text())[0];B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K)
for e in [(-1+s.I)/4,(-1-s.I)/4]:
 sub={ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:0,ts[5]:-s.Rational(1,2)-e,ts[6]:0};C=B.subs(sub);F=(Z*C*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)];dims,_=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print('e',e,'dims',dims,flush=True)
