from pathlib import Path
import sys,json,sympy as S,itertools,functools,time
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());lin=json.loads(Path('work/3754_homogeneous_axis_V.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));h=S.Symbol('hh');reports=[]
for zval in[S.Rational(-1,4),S.Integer(4)]:
 alpha=S.real_root(zval,3);K=S.QQ.algebraic_field(S.I,alpha);a=K.from_sympy(alpha);ii=K.from_sympy(S.I);z=a**3;xx=K.one/a-a*a
 class Adapter:
  zero=K.zero;one=K.one
  def __call__(self,v):
   if isinstance(v,type(K.one)):return v
   try:return K.convert(v)
   except Exception:return K.from_sympy(S.sympify(v))
 BA=Adapter();svar=S.Symbol('s');As=8*zval**3+36*zval**2+36*zval+9;Bs=6*zval*zval+11*zval+3;Cs=4*zval+1
 roots=S.solve(As*svar*svar+2*Bs*svar+Cs,svar)
 for sexpr in roots:
  # If s is not rational, use a second quadratic extension for this preliminary scan later.
  if not sexpr.is_Rational:continue
  sv=K.convert(sexpr);rv=K.one;gamma=-((2*z*z+11*z+K.convert(9))*sv*sv+2*(z+K.convert(3))*sv+K.one)/(a*(2*z+K.one));F=NativeQuadraticFunctionField(BA,gamma);fv=F.generator
  def lift(v):return NativeQuadraticFraction(F,v,K.zero)
  def evh(q):
   n,d=S.cancel(S.sympify(q,locals={'hh':h})).as_numer_denom()
   def ev(p):return sum((K.convert(c)*a**int(m[0])for m,c in S.Poly(p,h,domain=S.QQ).terms()),K.zero)
   return ev(n)/ev(d)
  V=[lift(evh(row[0])*sv+evh(row[2]))+lift(evh(row[1]))*fv for row in lin['V']];C=[[F.zero]*12 for _ in range(12)]
  for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
   co=F.zero
   for p,v in zip(row,V):
    val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=lift(val)*v
   C[i][j]=co;C[j][i]=-co
  @functools.lru_cache(None)
  def pf(ix):
   if not ix:return F.one
   return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
  P=pf(tuple(range(6)));border=all(not pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2));rec={'h_cube':str(zval),'s':str(sexpr),'gamma_over_h2':str(K.to_sympy(gamma/(a*a))),'P_nonzero':bool(P),'P_unit':bool(P.norm()),'all15borderPf_zero':border};reports.append(rec);print('LAST_TWO_BOUNDARY_SCAN',rec,flush=True)
M=fmpq_poly([-16,0,0,-13,0,0,4]);src=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration_certificate.json').read_text());hc=fmpq_mpoly_ctx.get(('h',));bad=[]
for j,v in enumerate(src['excluded_polynomials']):
 dc=fmpq_mpoly(v,hc).to_dict();n=max(m[0]for m in dc);p=fmpq_poly([dc.get((k,),0)for k in range(n+1)]);g=p.gcd(M)
 if g.degree()>0:bad.append({'index':j,'gcd':str(g)})
Path('work/3763_last_two_boundary_scan.json').write_text(json.dumps({'records':reports,'other_h_bad_conditions_at_minus125over16':bad,'seconds':time.monotonic()-st},indent=2)+'\n');print('OTHER_H_BAD',bad,flush=True)
