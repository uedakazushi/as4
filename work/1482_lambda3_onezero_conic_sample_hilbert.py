import json,sys,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
u=s.Symbol('u');K=s.QQ_I;rec=json.loads(Path('work/1465_lambda3_onezero_curve_conic2_hilbert_report.json').read_text());rows=[[K.from_sympy(s.expand(s.cancel(s.sympify(q,locals={'u':u}).subs(u,2))))for q in row]for row in rec['relations']];R=DM(rows,(6,16),K);RR,piv=R.rref();assert len(piv)==6;rel=[[(word//4,word%4,c)for word,c in enumerate(row)if c]for row in RR.to_list()];dims,stages=hilbert(rel,K,7);print('ONEZERO_CONIC_SAMPLE_HILBERT',dims,flush=True);N=R.nullspace().to_list();dual=[[(word//4,word%4,c)for word,c in enumerate(row)if c]for row in N];dd,ds=hilbert(dual,K,5);Path('work/1482_lambda3_onezero_conic_sample_hilbert_report.json').write_text(json.dumps({'scope':'ExactQQIonepointconic2u2,notgenericorKoszulproof','H_A':dims,'H_dual':dd,'stages_A':stages,'stages_dual':ds},indent=2)+'\n')
