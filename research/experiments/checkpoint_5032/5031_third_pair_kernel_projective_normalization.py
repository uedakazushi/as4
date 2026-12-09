from pathlib import Path
import sys,json,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
st=time.monotonic();src=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'));pd=json.load(open('work/5013_third_point_exact_source_verified.json'));kd=json.load(open('work/5018_third_component_degree2_filtration_verified.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2)
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
E=IteratedQuadraticAlgebra(K,decode(src['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(src['f_square'],E));Q=IteratedQuadraticAlgebra(F,decode(pd['aux_square'],F));rows={}
for label in ['8','10','13','15']:
 old=[decode(v,Q)for v in kd['pair_left_kernels'][label]];pivot=old[0];new=[]
 for j,v in enumerate(old):
  w=v/pivot;assert w*pivot==v;new.append(encode(w));print('PROJECTIVE_KERNEL_COORDINATE_NORMALIZED',label,j,len(json.dumps(new[-1])),time.monotonic()-st,flush=True)
 assert decode(new[0],Q)==Q.one;rows[label]=new;Path('work/5031_third_pair_projectively_normalized_kernels.json').write_text(json.dumps({'status':'PASS_EXACT_PROJECTIVE_KERNEL_NORMALIZATION','pivot_coordinate':0,'pair_left_kernels':rows,'seconds':time.monotonic()-st},indent=2)+'\n')
