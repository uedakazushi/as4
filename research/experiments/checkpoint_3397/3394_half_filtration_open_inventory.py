from pathlib import Path
import json,time,sympy as s
st=time.monotonic();rho=s.Symbol('rho',real=True);z=s.Symbol('z');d=json.loads(Path('work/3393_half_generic_quadratic_point_filtration.json').read_text());factorstrings=set();polys=set(['4*rho-1'])
for n in d['pivot_norms']:polys.add(str(s.sympify(n['real'],locals={'rho':rho})+s.I*s.sympify(n['imag'],locals={'rho':rho})));polys.add(n['den'])
for point in d['points']:
 for co in point:
  for part in co:polys.add(part['den'])
for text in polys:
 pp=s.Poly(s.sympify(text,locals={'rho':rho}),rho,domain=s.QQ_I);assert not pp.is_zero
 for f,e in pp.factor_list()[1]:
  if f.degree()>0:factorstrings.add(str(f.monic().as_expr()))
expr=s.prod(s.sympify(t,locals={'rho':rho})for t in factorstrings);both=s.expand(expr*s.conjugate(expr));p=s.Poly(both,rho,domain=s.QQ).sqf_part().monic();H=s.factor(p.as_expr());pointform=[]
def part(x):return s.cancel((s.sympify(x['real'],locals={'rho':rho})+s.I*s.sympify(x['imag'],locals={'rho':rho}))/s.sympify(x['den'],locals={'rho':rho}))
for point in d['points']:pointform.append([str(s.factor(s.cancel((part(c[0])+z*part(c[1])).subs(rho,(1-s.I*z*z)/4))))for c in point])
rec={'status':'EXACT_NONEMPTY_UNIFORM_FILTRATION_OPEN_FACTOR_INVENTORY','factor_count_over_Qi':len(factorstrings),'factors_over_Qi':sorted(factorstrings),'rational_squarefree_exclusion':str(H),'nonzero_at_rho2':H.subs(rho,2)!=0,'point_vectors_on_z_cover':pointform,'z_square':'i*(4rho-1)','seconds':time.monotonic()-st};Path('work/3394_half_filtration_open_inventory.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('HALF_UNIFORM_AS_CANDIDATE_OPEN',H,'factors',sorted(factorstrings),'point_vectors',pointform,time.monotonic()-st,flush=True)
