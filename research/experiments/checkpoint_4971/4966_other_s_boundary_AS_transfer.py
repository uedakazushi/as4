from pathlib import Path
import sys,json,time,itertools
import sympy as S
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
st=time.monotonic();zs=S.Symbol('z');B=GaussianMultivariateFunctionField(zs);F=IteratedQuadraticAlgebra(B,2);r=F.generator;z=F(B(zs));rr=S.sqrt(2)
def decode(v,K):
 if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
 return NativeQuadraticFraction(K,decode(v[0],K.base),decode(v[1],K.base))
def polynomial(expr):
 pp=S.Poly(expr,zs,extension=rr);out=F.zero
 for(e,),co in pp.terms():
  co=S.expand(co);bb=co.coeff(rr);aa=S.expand(co-bb*rr);assert aa.is_Rational and bb.is_Rational;out+=(F(int(aa.p))/int(aa.q)+r*F(int(bb.p))/int(bb.q))*z**int(e)
 return out
def expression(text):
 a,b=S.sympify(text).as_numer_denom();return polynomial(a)/polynomial(b)
record=json.load(open('work/4964_other_s_normalized_primitive_candidate_verified.json'));source=json.load(open('work/4947_other_s_conic_rationalization_verified.json'));scale=expression(record['scale']);W=[scale*decode(v,F)for v in source['W']]
def evaluate_leaf(v,at):
 den=v.den(at);assert den;return B(S.Rational(str(v.real(at))))/B(S.Rational(str(den)))+B(S.I)*B(S.Rational(str(v.imag(at))))/B(S.Rational(str(den)))
def evaluate(v,at):return F(evaluate_leaf(v.a,at))+r*F(evaluate_leaf(v.b,at))
def infinity_leaf(v):
 den_degree=v.den.total_degree();lc=v.den.leading_coefficient();out=B.zero
 for pol,im in [(v.real,False),(v.imag,True)]:
  if not pol:continue
  degree=pol.total_degree();assert degree<=den_degree
  if degree==den_degree:out+=B(S.Rational(str(pol.leading_coefficient()))/S.Rational(str(lc)))*(B(S.I)if im else B.one)
 return out
def infinity(v):return F(infinity_leaf(v.a))+r*F(infinity_leaf(v.b))
W0=[evaluate(v,0)for v in W];Wi=[infinity(v/z**8)for v in W];assert any(full_norm(v)for v in W0)and any(full_norm(v)for v in Wi)
hs=S.Symbol('h');BH=GaussianMultivariateFunctionField(hs);KH=IteratedQuadraticAlgebra(BH,2);h=KH(BH(hs));rh=KH.generator;model=build_candidate(Path.cwd(),KH,h,rh);S0=(64+44*rh)*h**6+4*h**3+20*rh-28;original=original_tensors(model,KH);gw=[0,2,2,1];kappa=(40*r-57)/7

def constant_image(q,U,Rsign):
 def base(v):
  def poly(pp):
   assert all(int(e[0])%3==0 for e in pp.monoms());return sum((F(int(c.numerator))/int(c.denominator)*U**(int(e[0])//3)for e,c in pp.to_dict().items()),F.zero)
  return(poly(v.real)+F(S.I)*poly(v.imag))/poly(v.den)
 return base(q.a)+Rsign*base(q.b)
def conj_i(v):
 if isinstance(v,GaussianMultivariateFraction):return GaussianMultivariateFraction(v.K,v.real,-v.imag,v.den,False)
 return NativeQuadraticFraction(v.F,conj_i(v.a),conj_i(v.b))
reports=[]
for name,U,Rsign,boundary in [('z0',kappa,r,W0),('zinfinity',F.one,-r,Wi)]:
 for sign,rec in enumerate(original):
  target=[constant_image(S0*v/h**sum(gw[j]for j in[i//64,(i//16)%4,(i//4)%4,i%4]),U,Rsign)for i,v in enumerate(rec['tensor'])];actual=boundary if sign==0 else[conj_i(v)for v in boundary];index=next(i for i,v in enumerate(target)if full_norm(v));ratio=actual[index]/target[index];assert full_norm(ratio)and all(a==ratio*b for a,b in zip(actual,target)),('BOUNDARY_NOT_EQUAL',name,sign)
  print('PASS_EXACT_BOUNDARY_ORIGINAL_256_TENSOR_TRANSFER',name,sign,time.monotonic()-st,flush=True)
 reports.append({'boundary':name,'fzero_parameter_u':'kappa'if name=='z0'else'1','fzero_r_choice':'r'if name=='z0'else'-r','both_original256_tensor_lines_equal':True,'AS_transfer_from_716':True,'full_Aut_transfer_from_717':'Gm x mu2'})
result={'status':'PASS_BOTH_OTHER_S_PROJECTIVE_BOUNDARIES_ARE_KNOWN_FZERO_AS_CLASSES','records':reports,'closed_boundary_classes_distinct_by_717':True,'all_other_closed_AS_status_unproved':True,'seconds':time.monotonic()-st};Path('work/4966_other_s_boundary_AS_transfer_verified.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['seconds'],flush=True)
