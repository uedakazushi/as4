from pathlib import Path
import sympy as s,json
from flint import nmod_poly
x=s.Symbol('x3');p=s.sympify(Path('work/1268_lambda3_special_pointscheme/patch0_basis.txt').read_text().split(',')[0].replace('^','**'),locals={'x3':x,'ii':s.I});poly=s.Poly(p,x,domain=s.QQ_I);records=[]
for prime in list(s.primerange(17,50000)):
 if prime%4!=1:continue
 ii=next(k for k in range(2,prime)if k*k%prime==prime-1);coeff=[]
 for c in reversed(poly.all_coeffs()):
  a,b=c.as_real_imag();coeff.append((int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime)
 P=nmod_poly(coeff,prime)
 if P.degree()!=14:continue
 co,fs=P.factor();degrees=[(q.degree(),e)for q,e in fs];split=all(q.degree()==1 for q,e in fs) and len(fs)==13;records.append({'prime':prime,'i':ii,'degrees':degrees,'split':split})
 if split:
  print('FULLY_SPLIT_POINT_PATCH',prime,ii,degrees,flush=True);break
else:print('NO_FULL_SPLIT_UNDER_50000',flush=True)
Path('work/1301_lambda3_pointscheme_split_prime_report.json').write_text(json.dumps(records,indent=2)+'\n')
