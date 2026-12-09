import json,sympy as s
from pathlib import Path
from itertools import combinations
import sys
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
D=json.loads(Path('work/725_jordan_ore_1_1_2_2.json').read_text());p,r=s.symbols('p r');R=s.Matrix([[s.sympify(c,locals={'p':p,'r':r})for c in rr]for rr in D['relations']]).T;C6=s.zeros(6)
for(a,b),c in zip(combinations(range(6),2),D['skew_relation_matrix_coordinates']):C6[a,b]=s.sympify(c,locals={'p':p,'r':r});C6[b,a]=-C6[a,b]
W=(R*C6*R.T).applyfunc(s.cancel);rec=next(r for r in json.loads(Path('research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']=='curvilinear211');Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*w for w in wedges]);rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);C=(L*W*L.T).applyfunc(s.cancel);assert (Z*C*Z.T-W).applyfunc(s.cancel)==s.zeros(16)
N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);piv=N.T.rref()[1];N=N*N[list(piv),:].inv();pairs=list(combinations(range(12),2));v=s.Matrix([C[pairs[j]]for j in piv]);assert (N*v-s.Matrix([C[a,b]for a,b in pairs])).applyfunc(s.cancel)==s.zeros(66,1);scale=s.factor(v[4]);v=(v/scale).applyfunc(s.factor);print('SCALE',scale,flush=True)
for j,c in enumerate(v):print(j,s.factor(c),flush=True)
Path('work/728_normalized_ore_coordinates.json').write_text(json.dumps([str(c)for c in v],indent=2)+'\n');print('NORMALIZED_ORE_KERNEL_COORDINATES_PASS',flush=True)
