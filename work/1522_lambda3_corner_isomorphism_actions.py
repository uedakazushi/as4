import sys,json,sympy as s
from pathlib import Path
u=s.Symbol('u');v=s.symbols('v:15');loc=dict(zip(map(str,v),v));data=json.loads(Path('certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_isomorphism_certificate.json').read_text());models={sgn:{loc[q]:s.sympify(text,locals={'u':u})for q,text in json.loads(Path('work/1495_lambda3_onezero_F0_corner_'+str(sgn)+'_hilbert_report.json').read_text())['values'].items()}for sgn in(1,-1)};reports=[]
for sign,su in models.items():
 for action in data['all_twelve_exact_actions']:
  cv=[s.sympify(q,locals=loc)for q in action['coordinates']];low=[s.expand(cv[j].subs(su,simultaneous=True))for j in(0,1,6)]
  if low[0]or not low[1]or s.cancel(low[2]/low[1])!=1:continue
  factor=low[1];values=[s.cancel(q.subs(su,simultaneous=True)/factor)for q in cv];up=s.factor(values[10]+values[13]);tp=values[14];target=next(sgn for sgn in(1,-1)if not s.cancel(tp-sgn*(4*up*up+1)))
  for j in range(15):assert not s.cancel(values[j]-models[target][v[j]].subs(u,up)),('Fullcoordinatemismatch',sign,j)
  print('CORNER_ACTION',sign,action['permutation'],action['d_sign'],'TOP',factor,'NEW_SIGN',target,'NEW_U',up,flush=True);reports.append({'source_sign':sign,'permutation':action['permutation'],'d_sign':action['d_sign'],'top_normalizing_factor':str(factor),'target_sign':target,'target_u':str(up),'all_fifteen_coordinates_checked':True})
Path('work/1522_lambda3_corner_isomorphism_actions_report.json').write_text(json.dumps({'scope':'FullStabUalreadyproved1441;allprojectivelynormalizedcorner-preservingactions,bothsigns,allcoordinatesexact;regularityisseparate','actions':reports},indent=2)+'\n')
