import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from functools import lru_cache
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from itertools import product
a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d]);p=int(sys.argv[1]);q=int(sys.argv[2]);L=p+q+p*q;assert p*q*L
val={0:1,1:p,5:q,6:s.Rational(q*L,p),10:s.Rational(p,q),11:1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([val.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
w=list((D['frame']*C*D['frame'].T).applyfunc(s.expand))
tail=Path('work/1915_rank1_apolar_filtration.py').read_text().split('coords={0:s.eye(1)}',1)[1];tail=tail.replace('work/1915_rank1_apolar_filtration.json',f'work/2002_jordan_zero_p{p}_q{q}.json');exec('coords={0:s.eye(1)}'+tail)
