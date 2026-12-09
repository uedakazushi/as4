import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from exact_polynomial_span import certify_polynomial_span
paths=['work/1240_lambda3_projected_a6_chi-1_report.json']+['work/1244_lambda3_prime'+str(j)+'_projected_a6_chi-1_report.json'for j in(1,2)];records=[json.loads(Path(p).read_text())for p in paths];first=records[0];crt=None;modulus=1;pivots=None
for rec in records:
 assert rec['target_L_polynomials']==first['target_L_polynomials'];prime=rec['prime'];E,rank=nmod_mat(rec['kernel_vectors'],prime).rref();rows=[[int(co)for co in row]for row in E.tolist()[:rank]];current=[next(j for j,a in enumerate(row)if a)for row in rows]
 if pivots is None:pivots=current
 else:assert current==pivots
 raw=[a for row in rows for a in row]
 if crt is None:crt=raw;modulus=prime
 else:
  inverse=pow(modulus%prime,-1,prime);crt=[a+modulus*((b-a)*inverse%prime)for a,b in zip(crt,raw)];modulus*=prime
 coeffs=[_integer_rational_reconstruction(a,modulus,s.ZZ)for a in crt];print('KERNEL_CRT',prime,'BITS',modulus.bit_length(),'RECOVERED',sum(q is not None for q in coeffs),'OF',len(coeffs),flush=True)
assert all(a is not None for a in coeffs),'Moreprimesneeded';x=s.symbols('x:12');R,*v=ring(list(x),s.QQ);loc={str(q):q for q in x};ls=[R.from_expr(s.sympify(p,locals=loc))for p in first['target_L_polynomials']];L=[sum((R.domain.convert(coeffs[k*len(ls)+j])*ls[j]for j in range(len(ls))),R.zero)for k in range(len(pivots))];data=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());Q=[R.from_expr(s.sympify(p,locals=loc))for p in data['Schur_constraints']];P=R.from_expr(s.sympify(data['Pfaffian_numerator'],locals=loc));actions=data['actions']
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
labels=first['source_labels'];sources=[compressed(rawsource(lab)).quo_ground(R.domain.convert(s.Rational(lab['scale'])))for lab in labels];targets=[compressed(P*p).quo_ground(R.domain(6))for p in L];print('RECONSTRUCTED_LINEAR_POLYNOMIALS',list(map(str,L)),flush=True);certificate=certify_polynomial_span(sources,targets,max_primes=12);cache={}
for linear,identity in zip(L,certificate['identities']):
 answer=R.zero
 for item in identity:
  j=item['source']
  if j not in cache:cache[j]=projection(rawsource(labels[j])).quo_ground(R.domain.convert(s.Rational(labels[j]['scale'])))
  answer+=R.domain.convert(s.Rational(item['coefficient']))*cache[j]
 assert answer==P*linear,'FullQQidentitydidnotlift';print('FULL_QQ_PROJECTED_LINEAR_IDENTITY_PASS',flush=True)
contents=[];primitive=[]
for pp in L:
 expr=pp.as_expr();coefs=[s.Poly(s.expand(expr).coeff(z),*x[:3],domain=s.QQ)for z in x[3:]];gg=next(p for p in coefs if not p.is_zero)
 for p in coefs:
  if not p.is_zero:gg=s.gcd(gg,p)
 content=s.factor(gg.as_expr());rest=s.cancel(expr/content);contents.append(str(content));primitive.append(str(s.factor(rest)));print('LINEAR_CONTENT',content,'PRIMITIVE',s.factor(rest),flush=True)
report={'status':'PASS','linear_polynomials':list(map(str,L)),'contents':contents,'primitive_linear_forms':primitive,'source_labels':labels,'compressed_exact_certificate':certificate,'full_QQ_identity_verified':True,'identity':'Pnum*L=sum QQcoefficient * S3Reynolds(Schur_constraint*monomial);thereforeLnecessaryonlowproduct!=0,P!=0','CRT_primes':[r['prime']for r in records],'limitations':['No regularity or wholeprojectionclassificationclaim.','Dividingcontentrequiresseparateproofitdoesnotvanishorboundarycaseanalysis.']};Path('work/1245_lambda3_projected_kernel_CRT_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_LAMBDA3_ADDITIONAL_P_LINEAR_IDENTITIES_PASS',flush=True)
