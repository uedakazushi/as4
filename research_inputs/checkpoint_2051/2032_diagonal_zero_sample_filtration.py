import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from functools import lru_cache
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}).subs(u,1) for co in row] for row in r['kernel']]);from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from itertools import product
a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,2*a*c-b*d,c*d]);mode=sys.argv[1]
val={0:1,1:1,2:2,5:1,6:-s.Rational(13,11),10:1,11:1} if mode=='main' else {0:1,6:1,10:2,11:1};C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
assert C.rank()==6;w=list((D['frame']*C*D['frame'].T).applyfunc(s.expand));tail=Path('work/1915_rank1_apolar_filtration.py').read_text().split('coords={0:s.eye(1)}',1)[1];tail=tail.replace('work/1915_rank1_apolar_filtration.json',f'work/2032_diagonal_zero_{mode}_filtration.json');exec('coords={0:s.eye(1)}'+tail)
