import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from functools import lru_cache
# Reuse the verified fixed sample apolar coordinates, without running its old edge search.
source=Path('work/2032_diagonal_zero_sample_filtration.py').read_text();source=source.split("tail=Path",1)[0];sys.argv=['2032','main'];ns={};exec(source,ns);w=ns['w'];dims=[1,4,6,4,1];coords={0:s.eye(1)};words={0:[0]}
for n in range(1,5):
 flat=s.Matrix(4**n,4**(4-n),w);rows=list(flat.T.rref()[1]);B=flat[rows,:];cols=list(B.rref()[1]);coords[n]=(flat[:,cols]*B[:,cols].inv()).applyfunc(s.expand);words[n]=rows
z=s.Symbol('z');M=s.Matrix([[coords[2][4*word,j]+z*coords[2][4*word+1,j] for j in range(6)] for word in words[1]])
from itertools import combinations
gcd=s.Integer(0)
for cols in combinations(range(6),4):gcd=s.gcd(gcd,s.factor(M[:,cols].det()))
print('S_LINE_RANKDROP_GCD',s.factor(gcd),flush=True)
for z0 in s.solve(gcd,z):print('Z',z0,'ANN',M.subs(z,z0).T.nullspace(),flush=True)
