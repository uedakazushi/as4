"""QQ(zeta_3)[tau] extended gcd, lifted to full QQ[k,tau] identities."""
from pathlib import Path
import sympy as S,json,time,importlib,resource
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));start=time.monotonic();m=importlib.import_module('8218_univariate_quotient_lift');k,t=S.symbols('k tau');z=(-1+S.sqrt(-3))/2;K=S.QQ.algebraic_field(z);data=json.load(open('work/8312_quadratic_carrier_actual_numerators.json'))
def fieldpoly(N):
 coeff={}
 for a,b,n in N:
  p,q=coeff.get(b,(S.Rational(0),S.Rational(0)));v=S.Rational(n)
  if a%3==0:p+=v
  elif a%3==1:q+=v
  else:p-=v;q-=v
  coeff[b]=(p,q)
 return S.Poly.from_dict({(b,):p+q*z for b,(p,q)in coeff.items()if p or q},t,domain=K)
def lift(F):
 out={}
 for (b,),c in F.rep.to_dict().items():
  values=c.to_list();assert len(values)<=2
  for i,v in enumerate(reversed(values)):
   if v:out[i,int(b)]=m.fmpq(str(v))
 return m.ctx.from_dict(out)
candidates=[];diagnostics=[]
for word in [17592186175744,8590000129,8858435584]:
 by={r['source']:r for r in data['records']if r['word']==word};Nc=m.poly(by[178]['N']);assert Nc==m.k*m.k+m.k+1
 F=fieldpoly(by[1419]['N']);G=fieldpoly(by[216]['N']);a,b,h=S.gcdex(F,G);assert a*F+b*G==h
 rest=h;exps=[0]*21;images=[fieldpoly(m.terms(sf))for sf in m.SF]
 for i,image in enumerate(images):
  if image.is_zero:raise ValueError('quadratic quotient kills a known S21 unit')
  while rest.degree()>0:
   factor=S.gcd(rest,image)
   if factor.degree()<=0:break
   rest=rest.exquo(factor);exps[i]+=1
 diagnostics.append(dict(word=word,quotient_degrees=[F.degree(),G.degree()],gcd_degree=h.degree(),residual_degree=rest.degree()))
 print('QUADRATIC_CARRIER_GCD',word,F.degree(),G.degree(),h.degree(),rest.degree(),flush=True)
 if rest.degree()>0:continue
 U=m.one
 for sf,e in zip(m.SF,exps):U*=sf**e
 Q=fieldpoly(m.terms(U)).exquo(h);weights={1419:lift(Q*a),216:lift(Q*b)};residual=U-sum((w*m.poly(by[key]['N'])for key,w in weights.items()),m.zero);C,rem=divmod(residual,Nc);assert not rem;weights[178]=C
 assert sum((w*m.poly(by[key]['N'])for key,w in weights.items()),m.zero)==U
 coeff=[dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=m.terms(w))for key,w in weights.items()if w]
 count=sum(len(r['polynomial_weight'])for r in coeff);digits=max(len(v)for r in coeff for x,y,v in r['polynomial_weight']);print('QUADRATIC_CARRIER_UNIT',word,count,digits,flush=True)
 candidates.append(dict(word=word,carrier=178,coefficients=coeff,target_unit_N=m.terms(U),target_known_S21_powers=exps,unit_anchor_source=None,all_unit_anchor_sources=[],unknown_polynomial_inverse_used=False,polynomial_weight_terms=count,max_weight_coefficient_characters=digits))
Path('work/8313_quadratic_carrier_units.json').write_text(json.dumps(dict(status='POSITIVE_NUMBER_FIELD_GCD_UNITS_FULL_QQ_BIVARIATE_LIFTS_REQUIRE_INDEPENDENT_ZZ',input_raw_sha256=data['input_raw_sha256'],quadratic_carrier='k^2+k+1',coefficient_field='QQ[zeta]/(zeta^2+zeta+1)',candidates=candidates,diagnostics=diagnostics,seconds=time.monotonic()-start,matrix_operation_applied=False),indent=2)+'\n')
