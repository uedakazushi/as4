import json,sys,sympy as s
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
v=s.symbols('v:15');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];loc=dict(zip(map(str,v),v));R,*rv=ring(odd,s.QQ);rec=json.loads(Path('work/1528_lambda3_allzero_odd_rankthree_data.json').read_text());Q=[R.from_expr(s.sympify(text,locals=loc))for text in rec['Q']];sources=[]
for q in Q:
 if not q:continue
 degree=max(map(sum,q.monoms()));assert set(map(sum,q.monoms()))=={degree}
 for inds in combinations_with_replacement(range(9),6-degree):
  term=R.one
  for j in inds:term*=rv[j]
  sources.append(q*term)
r=json.loads(Path('work/1535_lambda3_allzero_normal_determinants_report.json').read_text());dl=s.sympify(r['detL'],locals=loc);dr=s.sympify(r['detR'],locals=loc);P=s.sympify(rec['P'],locals=loc);expr=s.expand(dl*P);real=s.expand(expr).coeff(s.I,0);imag=s.expand(expr).coeff(s.I,1);assert s.expand(real+s.I*imag-expr)==0;targets=[R.from_expr(real),R.from_expr(imag),R.from_expr(s.expand(dl*dr))];print('ALLZERO_NORMAL_GRAPH_SPAN_INPUT',len(sources),'TARGETS',len(targets),flush=True)
try:
 report=certify_polynomial_span(sources,targets,max_primes=6);Path('work/1543_lambda3_allzero_normal_graph_span_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ALLZERO_NORMAL_GRAPH_DEGREE6_IDENTITIES_PASS',flush=True)
except AssertionError as ex:print('ALLZERO_NORMAL_GRAPH_SPAN_FAILED',str(ex),flush=True);raise
