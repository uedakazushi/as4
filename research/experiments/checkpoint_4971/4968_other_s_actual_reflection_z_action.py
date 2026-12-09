from pathlib import Path
import sys,json,time,functools,itertools
import sympy as S
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();zs=S.Symbol('z');B=GaussianMultivariateFunctionField(zs);F=IteratedQuadraticAlgebra(B,2);r=F.generator;z=F(B(zs));rec=json.load(open('work/4947_other_s_conic_rationalization_verified.json'))
def dec(v,K):
 if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
 return NativeQuadraticFraction(K,dec(v[0],K.base),dec(v[1],K.base))
W=[dec(v,F)for v in rec['W']];u=dec(rec['u_of_z'],F);C=(835-592*r)/2116;Cm=(835+592*r)/2116;km=(-40*r-57)/7;m=(1273+900*r)/23;assert m*m==Cm*km/C
@functools.cache
def pol(text,sign):return sum((F(int(c.numerator))/int(c.denominator)*(sign*m*z)**int(e[0])for e,c in fmpq_mpoly(text,B.context).to_dict().items()),F.zero)
def base(v,sign):return(pol(str(v.real),sign)+F(S.I)*pol(str(v.imag),sign))/pol(str(v.den),sign)
def target(v,sign):return base(v.a,sign)-r*base(v.b,sign)
perm=[3,2,1,0];reflected=[u**sum(j in [1,2]for j in[a,b,c,d])*W[64*perm[a]+16*perm[b]+4*perm[c]+perm[d]]for a,b,c,d in itertools.product(range(4),repeat=4)];matches=[]
for sign in [1,-1]:
 image=[target(v,sign)for v in W];idx=next(i for i,v in enumerate(image)if full_norm(v));ratio=reflected[idx]/image[idx]
 if full_norm(ratio)and all(a==ratio*b for a,b in zip(reflected,image)):matches.append(sign);print('PASS_ACTUAL_REFLECTION_SIGN',sign,time.monotonic()-st,flush=True)
assert len(matches)==1
result={'status':'PASS_ACTUAL_NORMALIZED_OTHER_S_REFLECTION_ON_ALL256_TENSOR_COMPONENTS','z_reflection_sign':matches[0],'z_reflection_constant':'(1273+900*r)/23','action':'(r,u,z)->(-r,1/u,sign*m*z)','actual_generator_matrix':'J*diag(1,u,u,1)','constant_square_equals_Cminus_kappaminus_over_Cplus':True,'seconds':time.monotonic()-st};Path('work/4968_other_s_actual_reflection_z_action_verified.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['seconds'],flush=True)
