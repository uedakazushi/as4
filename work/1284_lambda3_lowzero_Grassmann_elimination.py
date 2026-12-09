import json,sys,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];loc={str(x):x for x in v};QQ=[]
for name in('odd_quadratics','even_quadratics'):
 QQ +=[s.sympify(p,locals=loc)for p in json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text())['quadratic_polynomials']]
high=[v[j]for j in(11,12,14)];L=s.Matrix([[s.diff(p,x)for x in high]for p in QQ[2:]]);print('DETERMINANT',s.factor(L.det()),flush=True);sol=L.inv()*s.Matrix([-p.subs(dict.fromkeys(high,0))for p in QQ[2:]]);sol=sol.applyfunc(s.factor);print('HIGH_SOLUTIONS',list(map(str,sol)),flush=True)
report={'high_solutions':{str(x):str(p)for x,p in zip(high,sol)},'determinant':str(s.factor(L.det())),'cases':{}}
for name,su in [('twozero',{v[0]:0,v[1]:0,v[6]:1}),('onezero',{v[0]:0,v[1]:1})]:
 hs={x:s.factor(p.subs(su))for x,p in zip(high,sol)};pp=[]
 for p in D['bordered_generators']:
  q=s.factor(p.as_expr().subs(su).subs(hs,simultaneous=True));pp.append(str(q))
 P=s.factor(D['pfaffian'].as_expr().subs(su).subs(hs,simultaneous=True));report['cases'][name]={'high':{str(x):str(p)for x,p in hs.items()},'bordered':pp,'P':str(P)};print('CASE',name,'P',P,'BORDERED',pp[:4],flush=True)
Path('work/1284_lambda3_lowzero_Grassmann_elimination_report.json').write_text(json.dumps(report,indent=2)+'\n')
