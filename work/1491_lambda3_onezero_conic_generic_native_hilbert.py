import sys,json,time,hashlib,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField
from exact_multivariate_hilbert import hilbert
u=s.Symbol('u');F=GaussianRationalFunctionField(u);K=s.QQ_I.frac_field(u);path=Path('work/1465_lambda3_onezero_curve_conic2_hilbert_report.json');rec=json.loads(path.read_text());rows=[];count=0;start=time.monotonic()
for row in rec['relations']:
 out=[]
 for text in row:
  expr=s.sympify(text,locals={'u':u});q=F.from_sympy(expr);assert not(K.from_sympy(F.to_sympy(q))-K.from_sympy(expr));out.append(q);count+=1
 rows.append(out)
rel=[[(word//4,word%4,q)for word,q in enumerate(row)if q]for row in rows];print('NATIVE_GAUSSIAN_RELATION_CONTROL_PASS',count,'SECONDS',time.monotonic()-start,flush=True);dims,stages=hilbert(rel,F,6);assert dims[:5]==[1,4,10,20,35];print('ONEZERO_CONIC_GENERIC_EXACT_HILBERT',dims,'SECONDS',time.monotonic()-start,flush=True);Path('work/1491_lambda3_onezero_conic_generic_native_hilbert_report.json').write_text(json.dumps({'scope':'ExactQQ(i)(u)genericcandidatefamily;notnumericalspecialization','source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'backend':'nativeFLINTcomplexunivariatepolynomialfractions','independent_control':'1490:663exactSymPyfieldcomparisonsand96inputcoefficientchecks','H_A':dims,'stages':stages,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
