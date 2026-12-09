from pathlib import Path
import sys,json,time,itertools,functools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
st=time.monotonic();d=json.load(open('work/5016_third_elliptic_polynomial_gauge_tensor_and_points.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2)
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
E=IteratedQuadraticAlgebra(K,decode(d['s_square'],K));Feta=IteratedQuadraticAlgebra(E,decode(d['f_square'],E));Q=IteratedQuadraticAlgebra(Feta,decode(d['aux_square'],Feta));F=E;W=[decode(v,F)for v in d['W']];points=[[decode(v,Q)for v in row]for row in d['points']];p=1009;at,im,roots=d['source_good_sample']
def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(v,roots):
 if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
 return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
sample=lambda v:ev(Q(v),roots)
def pivots(rows,ncols):
 mm=[[sample(v)for v in row]for row in rows];rank=0;cols=[]
 for j in range(ncols):
  pos=next((i for i in range(rank,len(mm))if mm[i][j]),None)
  if pos is None:continue
  mm[rank],mm[pos]=mm[pos],mm[rank];iv=pow(mm[rank][j],-1,p);mm[rank]=[v*iv%p for v in mm[rank]]
  for i in range(len(mm)):
   if i!=rank:
    co=mm[i][j];mm[i]=[(v-co*w)%p for v,w in zip(mm[i],mm[rank])]
  cols.append(j);rank+=1
  if rank==len(mm):break
 return cols
M=[[W[16*i+j]for j in range(16)]for i in range(16)];ix=pivots(M,16);assert len(ix)==6;A=[[M[i][j]for j in ix]for i in ix];assert all(A[i][j]==-A[j][i]for i in range(6)for j in range(6))
@functools.lru_cache(None)
def pf(ids):
 if not ids:return F.one
 return sum(((-1 if j%2==0 else 1)*A[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),F.zero)
pa=pf(tuple(range(6)));assert full_norm(pa);AI=[[F.zero]*6 for _ in range(6)]
for i,j in itertools.combinations(range(6),2):
 v=(-1 if (i+j+1)%2 else 1)*pf(tuple(k for k in range(6)if k not in [i,j]))/pa;AI[j][i]=v;AI[i][j]=-v
assert all(sum((A[i][k]*AI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i in range(6)for j in range(6))
C2=[[sum((M[i][ix[k]]*AI[k][j]for k in range(6)),F.zero)for j in range(6)]for i in range(16)];assert all(M[i][j]==sum((C2[i][k]*M[ix[k]][j]for k in range(6)),F.zero)for i in range(16)for j in range(16));print('THIRD_OUTER_RANK6_CANONICAL',ix,time.monotonic()-st,flush=True)
cols=pivots([[W[64*i+j]for j in range(64)]for i in range(4)],64);assert len(cols)==4;M3=[[W[4*i+j]for j in range(4)]for i in range(64)];assert all(M3[i][j]==F(S.I)*W[64*j+i]for i in range(64)for j in range(4));B3=[M3[i]for i in cols];red,piv=echelon([row+[F(int(i==j))for j in range(4)]for i,row in enumerate(B3)],8,F);assert piv==list(range(4));BI=[row[4:]for row in red];C3=[[sum((row[k]*BI[k][j]for k in range(4)),F.zero)for j in range(4)]for row in M3];word=next(i for i,v in enumerate(W)if full_norm(v));data={'representatives':{1:[{j:F.one}for j in range(4)],2:[{j:F.one}for j in ix],3:[{j:F.one}for j in cols],4:[{word:F.one}]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:[[v/W[word]]for v in W]}};print('THIRD_OUTER_ALL_CANONICAL',cols,word,time.monotonic()-st,flush=True)
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
def unit(v):
 if not full_norm(v):raise NonUnitPivotError('zero recursive norm')
result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True,coordinate_data=data);norms=result.pop('pivot_norms');assert len(norms)==189 and len(result['basis_trace'])==150
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]
report={'status':'PASS_THIRD_ELLIPTIC_DESCENDED_GENERIC_EXACT_FINITE_KOSZUL','canonical_degree2_words':ix,'canonical_degree3_words':cols,'top_word':word,'finite_filtration':result,'inner_norm_count':len(norms),'full_norms':[encode(full_norm(v))for v in norms],'seconds':time.monotonic()-st};Path('work/5017_third_component_polynomial_gauge_finite_Koszul_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
