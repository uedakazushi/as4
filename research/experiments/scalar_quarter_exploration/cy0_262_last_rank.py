import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_quarter_three_commutators_complete import pf
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
r=json.loads(Path('work/261_smooth_conic.json').read_text())[-1];B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');B=B.subs({ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,4)})
for I in combinations(range(10),6):
 p=s.factor(pf(B.extract(I,I)))
 if p and not p.free_symbols:break
print('unit',I,p,flush=True)
Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);R=(Z*B[:,I]).applyfunc(s.expand);M=s.kronecker_product(R,s.eye(4)).row_join(s.kronecker_product(s.eye(4),R));field=s.QQ_I.frac_field(*ts[:4]);D=DomainMatrix.from_Matrix(M).convert_to(field);N=D.nullspace();print('degree3rank',48-N.shape[0], 'nullity',N.shape[0],flush=True);assert (D*N.transpose()).is_zero_matrix
Path('work/262_last_rank.json').write_text(json.dumps({'unit_pivot':I,'pfaffian':str(p),'degree3_relation_rank':48-N.shape[0],'nullspace':[[str(t) for t in row] for row in N.to_Matrix().tolist()]},indent=2)+'\n')
