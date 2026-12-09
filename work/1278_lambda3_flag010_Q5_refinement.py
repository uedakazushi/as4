from pathlib import Path
import json,sys
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
exec(Path('work/1270_lambda3_conditional_flag010.py').read_text().split('if 6 not in piv')[0])
su={v[int(k[1:])]:s.sympify(p,locals=loc)for k,p in rec['high_solutions'].items()};extra=[]
for typ in('odd_quadratics','even_quadratics'):
 rr=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+typ+'.json').read_text())
 for text in rr['quadratic_polynomials']:
  p=s.cancel(s.sympify(text,locals=loc).subs(su,simultaneous=True).subs(axis,simultaneous=True).subs(flag,simultaneous=True));num,den=p.as_numer_denom();num=s.factor(num);print('QFACTOR',num,flush=True)
  pp=s.Poly(num,a,b,c,domain=K)
  if all(m[0]>=1 for m in pp.monoms()):pp=pp.exquo(s.Poly(a,a,b,c,domain=K))
  extra.append(pp.as_expr())
print('GB_START',flush=True);G=s.groebner(polys+extra,a,b,c,order='grevlex',domain=K);report={'scope':'Conditionalflag010,Aaxisnonzero;divisionbyaassumedonlyhere.','extra_constraints':list(map(str,extra)),'basis':[str(s.factor(p.as_expr()))for p in G.polys]};Path('work/1278_lambda3_flag010_Q5_refinement_report.json').write_text(json.dumps(report,indent=2)+'\n');print('GB_DONE',len(G.polys),flush=True);print(*report['basis'],sep='\n',flush=True)
