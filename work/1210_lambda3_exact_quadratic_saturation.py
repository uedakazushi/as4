import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_finite_three_model import build_model
from exact_polynomial_span import certify_polynomial_span
D=build_model(True,'simple3_lambda3');R=D['ring'];v=D['variables'];parity=int(sys.argv[1])if len(sys.argv)>1 else 0;rec=json.loads(Path('work/1209_lambda3_parity'+str(parity)+'_report.json').read_text());Q=[]
for vec in rec['vectors']:
 pp=R.zero
 for co,(j,k)in zip(vec,rec['target_quadratics']):
  cc=_integer_rational_reconstruction(co,rec['prime'],s.ZZ);assert cc is not None
  pp+=R.domain.convert(cc)*v[j]*v[k]
 Q.append(pp)
print('QQ_CANDIDATE_QUADRATICS',list(map(str,Q)),flush=True);sources=[D['generators'][j]*v[k]for j,k in rec['source_labels']];report=certify_polynomial_span(sources,[q*D['pfaffian']for q in Q],max_primes=12);report.update({'model':'simple3_lambda3','parity':parity,'quadratic_polynomials':list(map(str,Q)),'source_labels':[{'generator':j,'multiplier':k}for j,k in rec['source_labels']]});Path('work/1210_lambda3_exact_parity'+str(parity)+'_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('LAMBDA3_EXACT_QUADRATIC_SATURATION_PASS',parity,flush=True)
