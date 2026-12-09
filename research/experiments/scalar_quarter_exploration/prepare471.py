import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};vs=[z[j]for j in[4,5,8,10,11,14]];pars=[z[j]for j in[1,7,17]];h,g=s.symbols('h g');sub={v:0 for v in z};sub.update({v:v for v in vs+pars});sub.update({z[j]:1 for j in[0,12,16]});p=s.expand(s.sympify(D['pf'],locals=ns).subs(sub));es=[]
for value in D['E'].values():
 e=s.expand(4*s.sympify(value,locals=ns).subs(sub))
 if e==0:continue
 P=s.Poly(e,*(vs+pars));mon=s.prod(v**min(ex[(vs+pars).index(v)]for ex,co in P.terms())for v in pars);es.append(s.cancel(e/mon))
es +=[h*p-1,g*s.prod(pars)-1];fmt=lambda e:str(e).replace('**','^');out='ring r=0,('+','.join(map(str,vs+pars+[h,g]))+'),dp;\nideal J='+','.join(map(fmt,es))+';\nideal G=slimgb(J);\nprint("BASIS");print(G);\nquit;\n';Path('work/471_cycle_chart.sing').write_text(out);Path('work/471_cycle_chart_generators.json').write_text(json.dumps({'basis':[0,12,16],'generators':list(map(str,es))},indent=2)+'\n')
