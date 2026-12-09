import json,time
from pathlib import Path
import sympy as s
start=time.monotonic();x=s.Symbol('x',real=True);K=s.QQ_I.frac_field(x);d=json.loads(Path('work/2745_curve_finite_filtration.json').read_text());cy=json.loads(Path('work/2744_curve_exact_cycle.json').read_text());raw=json.loads(Path('work/2740_curve_R_W.json').read_text());pool={};records=[]
def add(expr,kind):
 co=K.from_sympy(s.sympify(expr,locals={'x':x,'I':s.I}));assert co
 for name,poly in [('num',co.numer),('den',co.denom)]:
  if name=='num'and kind in ['point','W']:continue
  if poly.degree()<=0:continue
  key=str(poly.monic())
  if key not in pool:
   _,ff=s.factor_list(s.Poly(poly.as_expr(),x,domain=s.QQ_I));pool[key]=[str(f.monic().as_expr())for f,e in ff]
  records.append({'kind':kind,'part':name,'factors':pool[key]})
for co in d['norms']:add(co,'pivotnorm')
for co in cy['edge_norms']:add(co,'edgenorm')
for point in d['points']:
 for pair in point:
  for co in pair:
   if co!='0':add(co,'point')
for co in raw['W']:
 if co!='0':add(co,'W')
factors=sorted(set(f for r in records for f in r['factors']),key=lambda t:(s.degree(s.sympify(t,locals={'x':x,'I':s.I}),x),t));out={'factors':factors,'records':records,'unique_polynomials_factored':len(pool),'seconds':time.monotonic()-start};Path('work/2746_curve_open_factors.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_OPEN_FACTOR_UNION',json.dumps(factors,indent=2),time.monotonic()-start,flush=True)
