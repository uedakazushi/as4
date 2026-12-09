import json,sys,sympy as s
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
v=s.symbols('v:15');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];loc=dict(zip(map(str,v),v));R,*rv=ring(odd,s.QQ);rec=json.loads(Path('work/1528_lambda3_allzero_odd_rankthree_data.json').read_text());Q=[R.from_expr(s.sympify(text,locals=loc))for text in rec['Q']];P=R.from_expr(s.sympify(rec['P'],locals=loc));sources=[]
for q in Q:
 if not q:continue
 degree=max(map(sum,q.monoms()));assert set(map(sum,q.monoms()))=={degree}
 for inds in combinations_with_replacement(range(9),6-degree):
  mon=R.one
  for idx in inds:mon*=rv[idx]
  sources.append(q*mon)
forms=[v[7],v[9],v[8]-2*v[13],v[4]-2*v[5],v[3]-v[10]+v[13]];targets=[P*R.from_expr(v[2]*q*q)for q in forms];print('ALLZERO_SQUARED_FLAG_IDENTITY_INPUT',len(sources),len(targets),flush=True);report=certify_polynomial_span(sources,targets,max_primes=10);report['scope']='FullQQhomogeneousidentitiesP*v2*Lnecessaryallzero-rank3cross;noCASproperGBassumed';report['forms']=list(map(str,forms));Path('work/1563_lambda3_allzero_squared_flag_identities_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ALLZERO_SQUARED_FLAG_FULL_QQ_IDENTITIES_PASS',flush=True)
