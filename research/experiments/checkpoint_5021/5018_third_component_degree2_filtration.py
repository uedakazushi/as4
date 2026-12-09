from pathlib import Path
import sys,json,time,itertools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import null
st=time.monotonic();d=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'));pd=json.load(open('work/5013_third_point_exact_source_verified.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2)
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
E=IteratedQuadraticAlgebra(K,decode(d['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(d['f_square'],E));Q=IteratedQuadraticAlgebra(F,decode(pd['aux_square'],F));R=[[decode(v,F)for v in row]for row in d['R']];RQ=[[Q(v)for v in row]for row in R];p=1009;at,im,roots=pd['sample'];points=[[Q.zero,Q.one,Q(F(S.I)),Q.zero],[Q.zero,Q.one,-Q(F(S.I)),Q.zero]]+[[decode(v,Q)for v in row]for row in pd['points']]
def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(v,roots):
 if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
 return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
sample=lambda v:ev(Q(v),roots)
def mul(a,b):return[sum((RQ[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),Q.zero)for k in range(6)]
words=[[Q(int(i==j))for j in range(4)]for i in range(4)];pointmaps=[[mul(w,point)for w in words]for point in points];fixedkernels={}
for point_index in [0,1]:
 mat=[[pointmaps[point_index][j][i].a for j in range(4)]for i in range(6)];assert all(not v.b for row in pointmaps[point_index]for v in row);L=null(list(map(list,zip(*mat))),6,F);assert len(L)==3;fixedkernels[point_index]=[[Q(v)for v in row]for row in L];print('EXACT_FIXED_POINT_LEFT_KERNEL',point_index,time.monotonic()-st,flush=True)
lambdas={}
def cross(a,b):return[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
for label,ids in ref['ideal_point_subsets'].items():
 if len(ids)!=2:continue
 fixed,other=ids;assert fixed in [0,1];L=fixedkernels[fixed];T=[[sum((row[k]*pointmaps[other][j][k]for k in range(6)),Q.zero)for j in range(4)]for row in L];cols=list(map(list,zip(*T)));pair=next((a,b)for a,b in itertools.combinations(range(4),2)if any(sample(v)for v in cross(cols[a],cols[b])));co=cross(cols[pair[0]],cols[pair[1]]);lam=[sum((co[i]*L[i][j]for i in range(3)),Q.zero)for j in range(6)];assert any(lam)
 for idx in ids:
  for v in pointmaps[idx]:assert not sum((a*b for a,b in zip(lam,v)),Q.zero),('PAIR_RANK5_UPPER',label,idx)
 lambdas[int(label)]=lam;print('EXACT_PAIR_DEGREE2_RANK_UPPER5',label,pair,time.monotonic()-st,flush=True)
for label,triple in ref['filtration'].items():
 previous,point_idx,colon_label=triple;oldids=ref['ideal_point_subsets'][str(previous)];colonids=ref['ideal_point_subsets'][str(colon_label)]
 for j in colonids:
  v=mul(points[j],points[point_idx])
  if not oldids:assert not any(v)
  elif len(oldids)==1:
   for lam in fixedkernels[oldids[0]]:assert not sum((a*b for a,b in zip(lam,v)),Q.zero),('PRINCIPAL_COLON_CONTAINMENT',label,j)
  elif len(oldids)==2:assert not sum((a*b for a,b in zip(lambdas[previous],v)),Q.zero),('PAIR_COLON_CONTAINMENT',label,j)
 print('EXACT_ALL_LINEAR_GENERATOR_COLON_CONTAINMENTS',label,time.monotonic()-st,flush=True)
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]
Path('work/5018_third_component_degree2_filtration_verified.json').write_text(json.dumps({'status':'PASS_ALL_GENERIC_DEGREE2_PAIR_RANK_UPPERS_AND_COLON_CONTAINMENTS','fixed_left_kernels':{str(k):[[encode(v)for v in row]for row in rows]for k,rows in fixedkernels.items()},'pair_left_kernels':{str(k):[encode(v)for v in row]for k,row in lambdas.items()},'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_DEGREE2_FILTRATION_CORE',time.monotonic()-st,flush=True)
