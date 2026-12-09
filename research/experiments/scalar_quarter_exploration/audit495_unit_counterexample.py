import json,sympy as s
from pathlib import Path
a=s.Symbol('a',nonzero=True);z=s.symbols('z0:18');h,g=s.symbols('h g');ns={str(v):v for v in[*z,h,g]};R=json.loads(Path('work/487_9_8_generators.json').read_text());su={v:0 for v in z};su.update({z[0]:1/(16*a**6),z[1]:1/(2*a),z[2]:-1/(2*a),z[3]:1,z[6]:1,z[7]:1,z[13]:-4*a**3,z[16]:4*a**3,z[17]:1,z[10]:-2*a,z[11]:-2*a,z[14]:a});D=json.loads(Path('work/415_c0_four_points_real.json').read_text());p=s.cancel(s.sympify(D['pf'],locals=ns).subs(su));pars=[j for j in R['representative']if j not in R['basis']];su[h]=1/p;su[g]=1/s.prod(su[z[j]]for j in pars);print('p',s.factor(p),'g',s.factor(su[g]),flush=True)
for j,e in enumerate(R['generators']):
 ee=s.cancel(s.sympify(e.replace('^','**'),locals=ns).subs(su));num,den=ee.as_numer_denom();rem=s.rem(num,8*a**4+1,a)
 if rem!=0:print('NONZERO',j,s.factor(rem),flush=True)
print('DONE',flush=True)
