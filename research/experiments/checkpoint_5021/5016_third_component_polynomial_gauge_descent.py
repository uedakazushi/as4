from pathlib import Path
import sys,json,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();d=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'));pd=json.load(open('work/5013_third_point_exact_source_verified.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2)
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
E=IteratedQuadraticAlgebra(K,decode(d['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(d['f_square'],E));Q=IteratedQuadraticAlgebra(F,decode(pd['aux_square'],F));eta=F.generator;W=[decode(v,F)for v in d['W']];oldpoints=[[Q.zero,Q.one,Q(F(S.I)),Q.zero],[Q.zero,Q.one,-Q(F(S.I)),Q.zero]]+[[decode(v,Q)for v in row]for row in pd['points']];gw=[0,1,0,1];newW=[]
for idx,v in enumerate(W):
 word=[idx//64,(idx//16)%4,(idx//4)%4,idx%4];power=sum(gw[j]for j in word)-1;v=v*eta**power;assert not v.b;newW.append(v.a)
points=[[v*Q(eta)**(1-gw[j])for j,v in enumerate(row)]for row in oldpoints]
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
report={'status':'PASS_EXACT_ETA_GALOIS_DESCENT_OF_ALL256_THIRD_TENSOR_COEFFICIENTS','tensor_formula':'Wnew_word=eta^(number_of_b_d-1)*Wold_word','point_formula':'pnew_j=eta^(j=a_or_c)*pold_j','tensor_coefficient_field':'QQ(i)(r)(u)[Y]/(Y²=2(1+alpha)u(u²+c*u+delta³))','s_square':d['s_square'],'f_square':d['f_square'],'aux_square':pd['aux_square'],'W':[encode(v)for v in newW],'points':[[encode(v)for v in row]for row in points],'source_good_sample':pd['sample'],'seconds':time.monotonic()-st};Path('work/5016_third_elliptic_polynomial_gauge_tensor_and_points.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
