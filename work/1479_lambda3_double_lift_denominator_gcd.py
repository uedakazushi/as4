import json,sympy as s
from pathlib import Path
u=s.Symbol('u');result=[]
for name in('line','conic1'):
 rows=[];products=[]
 for order in('original','reverse'):
  text=Path('work/1475_lambda3_'+name+'_'+order+'_canonical_lift.out').read_text();assert'?'not in text and'CANONICAL_TARGET_LIFT_PASS'in text;part=text.split('DENOMS_BEGIN\n',1)[1].split('DENOMS_END',1)[0];dens=set(t.strip()for t in part.splitlines()if t.strip());factors={}
  for textden in dens:
   expr=s.sympify(textden.replace('^','**'),locals={'u':u})
   for f,e in s.factor_list(expr,u)[1]:
    f=s.Poly(f,u,domain=s.QQ).monic();key=str(f.as_expr());factors[key]=max(factors.get(key,0),int(e))
  prod=s.Poly(1,u,domain=s.QQ)
  for key in factors:prod*=s.Poly(s.sympify(key,locals={'u':u}),u,domain=s.QQ)
  products.append(prod);rows.append({'order':order,'factors':factors,'squarefree_product':str(prod.as_expr())});print('DOUBLE_LIFT_DENOMS',name,order,factors,flush=True)
 gg=s.gcd(*products);print('DOUBLE_LIFT_GCD',name,s.factor(gg.as_expr()),flush=True);result.append({'curve':name,'certificates':rows,'common_bad_polynomial':str(s.factor(gg.as_expr()))})
Path('work/1479_lambda3_double_lift_denominator_gcd_report.json').write_text(json.dumps({'scope':'TwoexactQQidentitiesforthesamecanonicaltargets,finiteexceptioncoverbycommonbadpolynomial','curves':result},indent=2)+'\n')
