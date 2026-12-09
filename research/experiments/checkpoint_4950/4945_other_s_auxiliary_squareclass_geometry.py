from pathlib import Path
import sys,json,time
import sympy as S
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();d=json.load(open('work/4940_other_s_exact_preparation.json'));us=S.Symbol('u');B=GaussianMultivariateFunctionField(us);K=IteratedQuadraticAlgebra(B,2)
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
F=IteratedQuadraticAlgebra(K,decode(d['f_square'],K));q=decode(d['aux_square'],F);rr=S.sqrt(2)
def exp(v):return B.to_sympy(v.a)+rr*B.to_sympy(v.b)
def fact(v):return S.factor(exp(v),extension=rr)
print('ETA_SQUARE',fact(F.square),flush=True);print('AUX_SQUARE_A',fact(q.a),flush=True);print('AUX_SQUARE_B',fact(q.b),flush=True);nn=q.norm();print('AUX_NORM',fact(nn),flush=True)
expr=S.cancel(exp(nn),extension=rr);num,den=expr.as_numer_denom();cn,fs=S.factor_list(num,us,extension=rr);cd,gs=S.factor_list(den,us,extension=rr);print('NORM_FACTOR_EXPONENTS',[m for p,m in fs],[m for p,m in gs],flush=True)
if all(m%2==0 for p,m in fs+gs):
 n=S.sqrt(cn/cd)*S.prod(p**(m//2)for p,m in fs)/S.prod(p**(m//2)for p,m in gs);print('NORM_SQRT',S.factor(n,extension=rr),flush=True)
 for sg in [1,-1]:print('BASE_AUX_RADICAND_SIGN',sg,S.factor(2*(exp(q.a)+sg*n),extension=rr),flush=True)
report={'status':'EXACT_AUXILIARY_SQUARECLASS_FACTOR_DIAGNOSTIC_ONLY','eta_square':str(fact(F.square)),'q_square_a':str(fact(q.a)),'q_square_b':str(fact(q.b)),'q_norm_factored':str(fact(nn)),'norm_factor_exponents_num':[m for p,m in fs],'norm_factor_exponents_den':[m for p,m in gs],'seconds':time.monotonic()-st};Path('work/4945_other_s_auxiliary_squareclass_geometry_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['seconds'],flush=True)
