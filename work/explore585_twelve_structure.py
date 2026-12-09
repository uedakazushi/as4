import json,sympy as s
from pathlib import Path
from itertools import combinations
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);z=s.symbols('z0:18');C=s.zeros(12)
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a,b]=v;C[b,a]=-v
for a,b in combinations(range(6),2):print(a,b,C[a,b])
