import json,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
j=json.load(open('work/281_cycle_polynomial_pf.json'));B=s.Matrix(j['B']);t=s.symbols('t:7');x=s.Symbol('x');a,b,p,d,e,f,g=t;start=time.monotonic()
sub={b:x*a*f/(p-d),e:-(x-1)*(p-d)*(p-f)/a,g:-(x-1)*d*(p-d)/(x*a)};BB=B.subs(sub,simultaneous=True).applyfunc(s.cancel);field=s.QQ_I.frac_field(x,a,p,d,f);rank=len(DomainMatrix.from_Matrix(BB[:5,:]).convert_to(field).rref()[1]);print('rankone SSrank',rank,'sec',time.monotonic()-start,flush=True)
pp=[s.expand(s.sympify(q).subs({p:0,d:0,f:0}))for q in j['pf8']];G=s.groebner([q for q in pp if q],a,b,e,g,domain=s.QQ_I.frac_field(x));print('middlezero GB',len(G),'sec',time.monotonic()-start,flush=True)
for q in G:print(s.factor(q),flush=True)
Path('work/281_cycle_components.json').write_text(json.dumps({'rankone_substitution':{str(k):str(v)for k,v in sub.items()},'rankone_generic_symmetric_rank':rank,'middlezero_pf8_GB':list(map(str,G))},indent=2)+'\n')
