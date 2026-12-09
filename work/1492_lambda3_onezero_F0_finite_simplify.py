import sympy as s,json,re
from pathlib import Path
l,z=s.symbols('ell z');free=s.symbols('v8 v9 v10 v13 v11 v12 v14');loc={str(q):q for q in[l,z]+list(free)};text=Path('work/1477_lambda3_onezero_F0_finite_fglm.out').read_text();gs=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in text.splitlines()if re.match(r'H\[\d+\]=',line)];p=s.Poly(gs[0],z);a,b,c=[s.factor(p.coeff_monomial(z**j))for j in(4,2,0)];disc=s.factor(b*b-4*a*c);print('QUARTIC_COEFFS',a,b,c,flush=True);print('TDISCRIMINANT',disc,flush=True);values={}
for var in free:
 q=next(q for q in gs[1:]if q.has(var));val=s.factor(-q.subs(var,0)/s.diff(q,var));values[str(var)]=s.sstr(val);print(var,val,flush=True)
Path('work/1492_lambda3_onezero_F0_finite_simplified.json').write_text(json.dumps({'a':str(a),'b':str(b),'c':str(c),'discriminant':str(disc),'coordinates':values},indent=2)+'\n')
