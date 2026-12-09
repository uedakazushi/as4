import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
R=s.Matrix([[s.sympify(c)for c in row]for row in json.loads(Path('work/1268_lambda3_special_relations.json').read_text())]);K=s.QQ_I;N=DM.from_Matrix(R.T).convert_to(K).nullspace().to_Matrix();assert N.shape==(10,16);relations=[[(j//4,j%4,K.from_sympy(N[k,j]))for j in range(16)if N[k,j]!=0]for k in range(10)];dims,stages=hilbert(relations,K,5);assert dims==[1,4,6,4,1,0];Path('work/1309_lambda3_special_quadratic_dual_report.json').write_text(json.dumps({'status':'PASS','dims':dims,'stages':stages,'scope':'ExactQQIquadraticdualHilbert;combinewithFrobeniusandexactKoszulfiltration.'},indent=2)+'\n');print('SPECIAL_QUADRATIC_DUAL_FINITE_PASS',flush=True)
