import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
u=s.Symbol('u');K=s.QQ_I;rec=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());rows=[[K.from_sympy(s.cancel(s.sympify(q,locals={'u':u}).subs(u,1)))for q in row]for row in rec['relations']];rel=[[(word//4,word%4,q)for word,q in enumerate(row)if q]for row in rows];dims,stages=hilbert(rel,K,10);print('CORNER_U1_H_A',dims,flush=True);Path('work/1498_lambda3_onezero_corner_sample_higher_report.json').write_text(json.dumps({'scope':'QQIonepointu1only;noKoszulclaim','H_A':dims,'stages':stages},indent=2)+'\n')
