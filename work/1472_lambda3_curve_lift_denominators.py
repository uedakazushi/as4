import json,sympy as s
from pathlib import Path
u=s.Symbol('u');summary=[]
for name in('line','conic1','conic2'):
 text=Path('work/1471_lambda3_curve_'+name+'_lift.out').read_text();assert 'CURVE_LIFT_QQ_IDENTITY_PASS'in text and '?'not in text;part=text.split('DENOMS_BEGIN\n',1)[1].split('DENOMS_END',1)[0];dens=set(q.strip()for q in part.splitlines()if q.strip());factors={}
 for textden in dens:
  expr=s.sympify(textden.replace('^','**'),locals={'u':u})
  for f,e in s.factor_list(expr,u)[1]:
   pp=s.Poly(f,u,domain=s.QQ).monic();key=str(pp.as_expr());factors[key]=max(factors.get(key,0),int(e))
 rec={'curve':name,'QQ_lift_scalar_checked':True,'unique_denominators':len(dens),'factors':factors};summary.append(rec);print('CURVE_LIFT_DENOMINATOR_FACTORS',name,rec,flush=True)
Path('work/1472_lambda3_curve_lift_denominators_report.json').write_text(json.dumps({'scope':'Allparameterfactorswheretheliftcertificatecannotbecancelled;finiteboundarycoverneeded','curves':summary},indent=2)+'\n')
