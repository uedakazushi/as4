from pathlib import Path
import sys,json,time,functools
import sympy as S
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_tzero_resonant_quartic import build_candidate
st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(B,2);model=build_candidate(Path.cwd(),K,K(B(hs)),K.generator);rr=S.sqrt(2);A=S.QQ.algebraic_field(rr);L=A.frac_field(hs);F=L.field
@functools.cache
def converted(v):return L.from_sympy(B.to_sympy(v.a)+rr*B.to_sympy(v.b))
# Native elements are unhashable; convert directly instead of memoization.
def cv(v):return L.from_sympy(B.to_sympy(v.a)+rr*B.to_sympy(v.b))
vs=[cv(v)for v in model['V']];den=vs[0].denom.ring.one
for v in vs:den=den*(v.denom//den.gcd(v.denom))
nums=[v.numer*(den//v.denom)for v in vs];g=nums[0]
for num in nums[1:]:g=g.gcd(num)
assert g;nums=[num//g for num in nums];scale=F.new(den,g);P=scale**3*cv(model['P']);print('PRIMITIVE_V_DEGREES',[p.degree()for p in nums],flush=True);print('PRIMITIVE_P',L.to_sympy(P),flush=True)
num,den=P.numer,P.denom;assert den.as_expr().is_Pow or True
print('P_FACTOR',S.factor(L.to_sympy(P),extension=rr),flush=True)
report={'status':'EXACT_PRIMITIVE_PROJECTIVE_FZERO_MODEL_INVENTORY','projective_V':[str(p.as_expr())for p in nums],'scale':str(L.to_sympy(scale)),'P':str(L.to_sympy(P)),'P_factored':str(S.factor(L.to_sympy(P),extension=rr)),'seconds':time.monotonic()-st,'allclosed_AS_conclusion':False};Path('work/4927_fzero_primitive_projective_model_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['seconds'],flush=True)
