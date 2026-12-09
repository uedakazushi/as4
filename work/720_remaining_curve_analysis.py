import sympy as s
from pathlib import Path
v=s.symbols('v:18');h=s.Symbol('h');loc={str(x):x for x in (*v,h)};polys=[s.sympify(q.replace('^','**'),locals=loc)for q in Path('work/718_generic_remaining_basis.txt').read_text().strip().split(',')];p=v[11]*(2+2*v[10]-v[11]+2*v[14]);su={v[j]:0 for j in (2,3,6,7,9,12,13,15,16,17)};su.update({v[4]:1,v[5]:(v[11]-2*v[10]-1)/2,h:1/p});eq=[]
for q in polys:
 num=s.cancel(q.subs(su,simultaneous=True)).as_numer_denom()[0]
 if num: eq.append(s.factor(num));print('EQUATION',s.factor(num),flush=True)
g=s.groebner(eq,v[10],v[11],v[14],order='grevlex');print('GB',flush=True)
for q in g.polys:print(s.factor(q.as_expr()),flush=True)
Path('work/720_remaining_curve_gb.json').write_text(__import__('json').dumps([str(q.as_expr())for q in g.polys],indent=2)+'\n')
