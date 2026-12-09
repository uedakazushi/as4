from pathlib import Path
import sys,json,time,itertools
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,GaussianMultivariateFraction
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
st=time.monotonic();B=GaussianMultivariateFunctionField(S.Symbol('h'));K=NativeQuadraticFunctionField(B,2);h=K(B(S.Symbol('h')));model=build_candidate(Path.cwd(),K,h,K.generator);W=original_tensors(model,K)[0]['tensor'];record=json.load(open('work/4919_uniform_fzero_helper_verified.json'));reference=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));generic=record['finite_filtration'];good=json.load(open('work/4914_fzero_uniform_localization_inventory_verified.json'));bad={tuple(g)for g in good['factors']};target=[g for g in record['all_localization_factors']if tuple(g)not in bad]
def qm(v,p):return int(v.numerator)*pow(int(v.denominator),-1,p)%p
def eval_pol(poly,at,p):return sum(qm(co,p)*pow(at,int(e[0]),p)for e,co in poly.to_dict().items())%p
def leaf(v,at,im,p):return (eval_pol(v.real,at,p)+im*eval_pol(v.imag,at,p))*pow(eval_pol(v.den,at,p),-1,p)%p
def value(v,at,im,rm,p):return(leaf(v.a,at,im,p)+rm*leaf(v.b,at,im,p))%p
def decode_leaf(v):
 from exact_gaussian_multivariate_function import GaussianMultivariateFraction
 from flint import fmpq_mpoly
 return GaussianMultivariateFraction(B,fmpq_mpoly(v['real'],B.context),fmpq_mpoly(v['imag'],B.context),fmpq_mpoly(v['den'],B.context))
pointsK=[[K(decode_leaf(v[0]))+K.generator*K(decode_leaf(v[1]))for v in row]for row in record['points']];out=[]
from flint import nmod_mat
import random
j=8;gco=target[j];p=1009
gp=nmod_poly([qm(fmpq(c),p)for c in gco],p);roots=[-int(f[0])*pow(int(f[1]),-1,p)%p for f,e in gp.factor()[1]if f.degree()==1 and e==1];assert roots;at=sorted(roots)[0];print("FACTOR8_PRIME_ROOT",p,at,flush=True)
ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rms=list(map(int,S.sqrt_mod(2,p,all_roots=True)));emb=list(itertools.product(ims,rms));field=Product(p,4);image=lambda v:field.vec([value(v,at,im,rm,p)for im,rm in emb]);points=[[image(v)for v in row]for row in pointsK];tensor=[image(v)for v in W];spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
matrices=[[[value(W[64*i+c],at,im,rm,p)for c in range(64)]for i in range(4)]for im,rm in emb];ranks=[nmod_mat(m,p).rank()for m in matrices];print('ALL_EMBEDDING_FIRST_FLAT_RANKS',ranks,flush=True);assert ranks==[4]*4
rng=random.Random(0);cols=None
for trial in range(10000):
 cc=sorted(rng.sample(range(64),4));dets=[int(nmod_mat([[row[c]for c in cc]for row in m],p).det())for m in matrices]
 if all(dets):cols=cc;break
assert cols;print('COMMON_FIRST_FLAT_MINOR',cols,dets,'trial',trial,flush=True)
def unit(v):
 if not v:raise NonUnitPivotError('norm zero')
for priority in ['lex','reverse','swap_first_two']:
 try:
  result=certify(tensor,field,lambda v:v.v[0],p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True,flattening_pivots={1:(list(range(4)),cols)},pivot_priority=priority);norms=result.pop('pivot_norms');assert all(norms);print('PASS_DIAGNOSED_FACTOR8',priority,len(norms),flush=True);Path('work/4926_factor8_common_minor_diagnosis_verified.json').write_text(json.dumps({'status':'PASS_FACTOR8_COMMON_FIRST_FLAT_MINOR_AND_FULL_FINITE_FILTRATION','factor':gco,'prime':p,'root':at,'embeddings':emb,'first_flattening_columns':cols,'first_flattening_minor_values':dets,'priority':priority,'norms':norms,'filtration':result,'generic_remaining_basis_trace_equal':result['basis_trace']==generic['basis_trace'][1:]},indent=2)+'\n');break
 except (NonUnitPivotError,ZeroDivisionError,AssertionError)as exc:print('NO_CERTIFICATE_PRIORITY',priority,type(exc).__name__,str(exc)[:100],flush=True)
