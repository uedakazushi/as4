import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
from exact_polynomial_span import verify_polynomial_span
rec=json.loads(Path('work/1245_lambda3_projected_kernel_CRT_certificate.json').read_text());data=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());x=s.symbols('x:12');R,*v=ring(list(x),s.QQ);loc={str(q):q for q in x};Q=[R.from_expr(s.sympify(q,locals=loc))for q in data['Schur_constraints']];P=R.from_expr(s.sympify(data['Pfaffian_numerator'],locals=loc));L=[R.from_expr(s.sympify(q,locals=loc))for q in rec['linear_polynomials']];actions=data['actions']
def actmon(m,a):
 mm=[0]*12;sign=1
 for j,e in enumerate(m):mm[a['maps'][j]]+=e;sign*=a['signs'][j]**e
 return tuple(mm),sign
@lru_cache(maxsize=100000)
def canonical(m):
 ims=[actmon(m,a)for a in actions];small=min(mm for mm,c in ims);return small,sum(c for mm,c in ims if mm==small)
def compressed(p):
 out={}
 for m,c in p.terms():
  mm,w=canonical(m)
  if w:out[mm]=out.get(mm,R.domain.zero)+c*w
 return R.from_dict(out)
def projection(p):
 out=R.zero
 for a in actions:
  dd={}
  for m,c in p.terms():mm,sgn=actmon(m,a);dd[mm]=c*sgn
  out+=R.from_dict(dd)
 return out

def rawsource(lab):
 p=Q[lab['quadratic']]
 for j in lab['multiplier']:p*=v[j]
 return p
labels=rec['source_labels'];sources=[compressed(rawsource(lab)).quo_ground(R.domain.convert(s.Rational(lab['scale'])))for lab in labels];targets=[compressed(P*p).quo_ground(R.domain(6))for p in L];assert verify_polynomial_span(sources,targets,rec['compressed_exact_certificate']);print('COMPRESSED_QQ_IDENTITIES_PASS',flush=True);cache={}
for linear,identity in zip(L,rec['compressed_exact_certificate']['identities']):
 answer=R.zero
 for item in identity:
  j=item['source']
  if j not in cache:cache[j]=projection(rawsource(labels[j])).quo_ground(R.domain.convert(s.Rational(labels[j]['scale'])))
  answer+=R.domain.convert(s.Rational(item['coefficient']))*cache[j]
 assert answer==P*linear;print('FULL_QQ_IDENTITY_PASS',flush=True)
print('PASS:twoexactQQprojectedPLidentities;noGFassumptionsinthisreplay',flush=True)
