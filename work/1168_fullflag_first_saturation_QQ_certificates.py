import sys,json;sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_finite_three_model import build_model
from exact_polynomial_span import certify_polynomial_span
import sympy as s
D=build_model(True,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=[w[1]for w in D['weights']];loc={str(x):x for x in D['symbols']};Q=[R.from_expr(s.sympify(q,locals=loc))for q in json.loads(Path('work/1164_fullflag_second_saturation_identity_report.json').read_text())['quadratic_candidates']]
for d,indices in((2,[0,1,2]),(3,[3,4])):
 sources=[];labels=[]
 for j,p in enumerate(D['generators']):
  w=sum(e*a for e,a in zip(p.monoms()[0],weights))
  for k in range(15):
   if w+weights[k]==4+d:sources.append(p*v[k]);labels.append({'generator':j,'multiplier':k})
 report=certify_polynomial_span(sources,[Q[j]*D['pfaffian']for j in indices],max_primes=12);report.update({'model':'simple3_flag_full','quadratic_indices':indices,'quadratic_polynomials':[str(Q[j])for j in indices],'source_labels':labels});Path('work/1168_fullflag_first_saturation_d'+str(d)+'_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('FIRST_STAGE_EXACT_CERTIFIED',d,flush=True)
