import sys,json;sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from scalar_quarter_finite_three_model import build_model
from exact_polynomial_span import certify_polynomial_span
D=build_model(True,'simple3_flag_full');R=D['ring'];v=D['variables'];weights=[w[1]for w in D['weights']];loc={str(q):q for q in D['symbols']};Q=[R.from_expr(s.sympify(q,locals=loc))for q in json.loads(Path('work/1164_fullflag_second_saturation_identity_report.json').read_text())['quadratic_candidates']];sources=[];labels=[]
for j,p in enumerate(D['generators']):
 w=sum(e*a for e,a in zip(p.monoms()[0],weights))
 for k in range(15):
  if w+weights[k]==4:sources.append(p*v[k]);labels.append({'kind':'Pfaffian','generator':j,'multiplier':[k]})
for j,p in enumerate(Q):
 w=sum(e*a for e,a in zip(p.monoms()[0],weights))
 for subset in combinations_with_replacement(range(15),3):
  if w+sum(weights[k]for k in subset)!=4:continue
  pp=p
  for k in subset:pp*=v[k]
  sources.append(pp);labels.append({'kind':'quadratic','generator':j,'multiplier':subset})
target=(v[0]-v[1]+v[6])**2*D['pfaffian'];report=certify_polynomial_span(sources,[target],max_primes=12);report.update({'source_labels':labels,'target':'(v0-v1+v6)^2*P','quadratic_candidates':list(map(str,Q))});Path('work/1169_fullflag_second_stage_exact_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('SECOND_STAGE_EXACT_QQ_CERTIFICATE_PASS',flush=True)
