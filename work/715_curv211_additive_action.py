import json,sympy as s
from pathlib import Path
from itertools import combinations
rec=next(r for r in json.loads(Path('research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']=='curvilinear211');N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);piv=N.T.rref()[1];N=N*N[list(piv),:].inv();v=s.symbols('v:18');lam=s.Symbol('lam');pairs=list(combinations(range(12),2));C=s.zeros(12)
for(a,b),co in zip(pairs,N*s.Matrix(v)):C[a,b]=co;C[b,a]=-co
P=s.eye(6);P[3,1]=lam;P[4,2]=lam;P12=s.diag(P,P);CP=(P12*C*P12.T).applyfunc(s.expand);new=s.Matrix([CP[pairs[j]]for j in piv]);assert N*new==s.Matrix([CP[a,b]for a,b in pairs]);print('ACTION_EXACTLY_PRESERVES_KERNEL',flush=True)
for j,co in enumerate(new):print(j,s.expand(co),flush=True)
Path('work/715_curv211_additive_action.json').write_text(json.dumps([str(c)for c in new],indent=2)+'\n')
