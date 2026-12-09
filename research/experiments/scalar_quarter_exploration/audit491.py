import json,sympy as s
from pathlib import Path
from itertools import combinations,permutations
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};h,g=s.symbols('h g');ns.update(h=h,g=g)
for key in['10_2','9_4']:
 R=json.loads(Path('work/487_'+key+'_generators.json').read_text());rep=R['representative'];basis=R['basis'];pure=[4,5,8,10,11,14];pars=[j for j in rep if j not in basis];sub={v:0 for v in z};sub.update({z[j]:1 for j in basis});sub.update({z[j]:z[j]for j in pure+pars});p=s.expand(s.sympify(D['pf'],locals=ns).subs(sub));PP=s.Poly(p,*[z[j]for j in pure+pars]);units=pars+[j for j in pure if min(ex[(pure+pars).index(j)]for ex,co in PP.terms())>0];actual=[]
 for v in D['E'].values():
  e=s.Poly(s.expand(s.sympify(v,locals=ns).subs(sub)),*[z[j]for j in pure+pars])
  if e.is_zero:continue
  mon=s.prod(z[j]**min(ex[(pure+pars).index(j)]for ex,co in e.terms())for j in units);actual.append(s.cancel(e.as_expr()/mon))
 actual +=[h*p-1,g*s.prod(z[j]for j in pars)-1];prepared=[s.sympify(v.replace('^','**'),locals=ns)for v in R['generators']];print(key,'LENS',len(actual),len(prepared),flush=True)
 for j,(a,b)in enumerate(zip(actual,prepared)):
  if s.expand(a-b)!=0:print('MISMATCH',j,s.factor(a-b),flush=True)
 print('P',p,flush=True)
