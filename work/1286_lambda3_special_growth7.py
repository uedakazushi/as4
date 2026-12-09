import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
R=[[s.sympify(c)for c in row]for row in json.loads(Path('work/1268_lambda3_special_relations.json').read_text())];K=s.QQ_I;relations=[[(j//4,j%4,K.from_sympy(R[j][k]))for j in range(16)if R[j][k]!=0]for k in range(6)];dims,stages=hilbert(relations,K,7);Path('work/1286_lambda3_special_growth7_report.json').write_text(json.dumps({'scope':'OnespecialQQIcandidateonly,noglobalorKoszulclaim.','dims':dims,'stages':stages},indent=2)+'\n');print('SPECIAL_GROWTH',dims,flush=True)
