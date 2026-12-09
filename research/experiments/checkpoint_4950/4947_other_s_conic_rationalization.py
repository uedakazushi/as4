from pathlib import Path
import sys,json,time,functools
import sympy as S
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();data=json.load(open('work/4940_other_s_exact_preparation.json'));us,zs=S.symbols('u z');B=GaussianMultivariateFunctionField(us);K=IteratedQuadraticAlgebra(B,2);u=K(B(us));r=K.generator

def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
F=IteratedQuadraticAlgebra(K,decode(data['f_square'],K));d=decode(data['aux_square'],F);C=(835-592*r)/2116;kappa=(40*r-57)/7;D=u**3+(209-156*r)/46*u**2+(-1614+1140*r)/46*u+(-3281+2320*r)/46;assert F.square==u*u*C*(u-1)*(u-kappa)/(D*D)
BZ=GaussianMultivariateFunctionField(zs);KZ=IteratedQuadraticAlgebra(BZ,2);z=KZ(BZ(zs));rz=KZ.generator;CZ=(835-592*rz)/2116;kZ=(40*rz-57)/7;UZ=(z*z-CZ*kZ)/(z*z-CZ);DZ=UZ**3+(209-156*rz)/46*UZ**2+(-1614+1140*rz)/46*UZ+(-3281+2320*rz)/46;eta=UZ*(UZ-1)*z/DZ
@functools.cache
def poly_eval(text):
 p=fmpq_mpoly(text,B.context);return sum((KZ(int(c.numerator))/int(c.denominator)*UZ**int(e[0])for e,c in p.to_dict().items()),KZ.zero)
def evalB(v):return(poly_eval(str(v.real))+KZ(S.I)*poly_eval(str(v.imag)))/poly_eval(str(v.den))
def evalK(v):return evalB(v.a)+rz*evalB(v.b)
def evalF(v):return evalK(v.a)+eta*evalK(v.b)
assert eta*eta==evalK(F.square) and eta*DZ/(UZ*(UZ-1))==z;ds=evalF(d);rr=S.sqrt(2);expr=BZ.to_sympy(ds.a)+rr*BZ.to_sympy(ds.b);num,den=S.cancel(expr,extension=rr).as_numer_denom();cn,fs=S.factor_list(num,zs,extension=rr);cd,gs=S.factor_list(den,zs,extension=rr);square=S.prod(p**(m//2)for p,m in fs)/S.prod(p**((m+1)//2)for p,m in gs);rad=S.cancel(cn/cd*S.prod(p for p,m in fs if m%2)*S.prod(p for p,m in gs if m%2),extension=rr);assert S.cancel(expr-rad*square**2,extension=rr)==0
print('PASS_EXACT_CONIC_RATIONALIZATION_AND_AUX_SQUARE_EXTRACTION',time.monotonic()-st,flush=True);print('AUX_SQUAREFREE_POLYNOMIAL_DEGREE',S.degree(rad,zs),flush=True);print('AUX_RADICAND',S.factor(rad,extension=rr),flush=True)
def cvpoly(expr):
 p=S.Poly(expr,zs,extension=rr);out=KZ.zero
 for(e,),co in p.terms():
  co=S.expand(co);bb=co.coeff(rr);aa=S.expand(co-bb*rr);assert aa.is_Rational and bb.is_Rational;cc=KZ(int(aa.p))/int(aa.q)+rz*KZ(int(bb.p))/int(bb.q);out+=cc*z**int(e)
 return out
def cv(expr):
 a,b=S.cancel(expr,extension=rr).as_numer_denom();return cvpoly(a)/cvpoly(b)
radZ=cv(rad);sqZ=cv(square);assert ds==radZ*sqZ**2;Q=IteratedQuadraticAlgebra(KZ,radZ)
def evalQ(v):return Q(evalF(v.a))+Q.generator*Q(evalF(v.b)*sqZ)
oldQ=IteratedQuadraticAlgebra(F,d);W=[evalF(decode(v,F))for v in data['W']];R=[[evalF(decode(v,F))for v in row]for row in data['R']];points=[[evalQ(decode(v,oldQ))for v in row]for row in data['points']]
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
result={'status':'PASS_EXACT_OTHER_S_CONIC_RATIONALIZATION_AND_SQUAREFREE_AUXILIARY_PULLBACK','parameter':'z=eta*D(u)/(u*(u-1))','u_of_z':encode(UZ),'eta_of_z':encode(eta),'aux_square':encode(radZ),'aux_squarefree_degree':int(S.degree(rad,zs)),'old_aux_sqrt_multiplier':encode(sqZ),'W':[encode(v)for v in W],'R':[[encode(v)for v in row]for row in R],'points':[[encode(v)for v in row]for row in points],'seconds':time.monotonic()-st,'full_finite_filtration_proved':False};Path('work/4947_other_s_conic_rationalization_verified.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['seconds'],flush=True)
