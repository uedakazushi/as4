from pathlib import Path
exec(Path('work/5558_K_deformation_Zmi_flat_filtration.py').read_text())
from flint import fmpq_poly
cache={}
def polyq(pp):return S.Poly(sum(S.Rational(str(c))*us**int(ex[0])for ex,c in pp.to_dict().items()),us,domain=S.QQ_I)
def gauss_parts(v):
 key=(str(v.real),str(v.imag),str(v.den))
 if key not in cache:
  n=polyq(v.real)+S.I*polyq(v.imag);d=polyq(v.den);h=n.gcd(d);n=n.exquo(h);d=d.exquo(h);lead=d.LC();cache[key]=(n.mul_ground(1/lead),d.monic())
 return cache[key]
polys={}
def put(pp):
 if not pp.is_zero and pp.degree()>0:pp=pp.monic();polys[str(pp.as_expr())]=pp
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(gauss_parts(v)[1])
 else:walk(v.a);walk(v.b)
for v in ww+[v for sp in spaces.values()for row in sp for v in row]+[v for pt in newpoints for v in pt]+[Q0.square]:walk(v)
for rows in data['representatives'].values():
 for row in rows:
  for v in row.values():walk(v)
for v in norms+[Q0.square]:
 if not isinstance(v,GaussianMultivariateFraction):v=full_norm(v)
 n,d=gauss_parts(v);put(n);put(d)
factors={}
for pp in polys.values():
 coef,ff=pp.factor_list();back=S.Poly(coef,us,domain=S.QQ_I)
 for f,e in ff:
  back*=f**e
  if f.degree()>0:f=f.monic();factors[str(f.as_expr())]=f
 assert back==pp
D=S.Poly(1,us,domain=S.QQ_I)
for f in factors.values():D*=f
Dstar=S.Poly.from_list(list(reversed(D.all_coeffs())),us,domain=S.QQ_I);common=D.gcd(Dstar).monic();Z=-S.I;delta=S.Poly((Z-2)**4*(us+1)**2-64*us*(Z-3)**2,us,domain=S.QQ_I);allowed=S.Poly(us*(us*us-1),us,domain=S.QQ_I)*delta;res=common
while(g:=res.gcd(allowed)).degree()>0:res=res.exquo(g)
print('GAUSSIAN_ZMI_LOCALIZATION','degree',D.degree(),'factors',len(factors),'residual_degree',res.degree(),flush=True)
print('GAUSSIAN_RESIDUAL_FACTORS',res.factor_list(),flush=True)
Path('work/5561_Zmi_Gaussian_localization.json').write_text(json.dumps({'status':'EXACT_GAUSSIAN_BASE_LOCALIZATION_NOT_YET_ALL_CLOSED','D_factors':list(factors),'D_coefficients':[str(c)for c in reversed(D.all_coeffs())],'reciprocal_common_coefficients':[str(c)for c in reversed(common.all_coeffs())],'residual_coefficients':[str(c)for c in reversed(res.all_coeffs())],'residual_factors':[str(f.monic().as_expr())for f,e in res.factor_list()[1]],'excluded_Delta':str(delta.monic().as_expr()),'seconds':time.monotonic()-st},indent=2)+'\n')
