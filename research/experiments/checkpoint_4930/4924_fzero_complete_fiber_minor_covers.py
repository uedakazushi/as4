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
for j,gco in enumerate(target):
 g=fmpq_poly(list(map(fmpq,gco)));chosen=None
 for p in S.primerange(1009,30000):
  p=int(p)
  if p%8!=1:continue
  gp=nmod_poly([qm(c,p)for c in g.coeffs()],p)
  if gp.degree()!=g.degree():continue
  roots=[-int(f[0])*pow(int(f[1]),-1,p)%p for f,e in gp.factor()[1]if f.degree()==1 and e==1]
  if not roots:continue
  ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rms=list(map(int,S.sqrt_mod(2,p,all_roots=True)));emb=list(itertools.product(ims,rms))
  for at in sorted(roots):
   try:
    assert all(eval_pol(v.den,at,p)for v in [model['P'].a,model['P'].b])
    assert all(value(model['P'],at,im,rm,p)for im,rm in emb)
    field=Product(p,4);image=lambda v:field.vec([value(v,at,im,rm,p)for im,rm in emb]);points=[[image(v)for v in row]for row in pointsK];tensor=[image(v)for v in W];spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
    def unit(v):
     if not v:raise NonUnitPivotError('complete-fiber norm zero')
    result=certify(tensor,field,lambda v:v.v[0],p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==197 and all(norms);assert result['basis_trace']==generic['basis_trace'];chosen={'factor':gco,'degree':g.degree(),'prime':p,'root':at,'all_i_r_embeddings':[list(e)for e in emb],'full_norm_values':norms,'finite_filtration':result,'all154_generic_basis_ranks_matched':True,'positive_only_minor_norm_certificate':True};break
   except (ZeroDivisionError,NonUnitPivotError,AssertionError,StopIteration) as exc:
    print('LOCAL_SAMPLE_NO_CERTIFICATE',j,p,at,type(exc).__name__,str(exc)[:100],flush=True)
  if chosen:break
 if not chosen:raise AssertionError(('NO_LOCAL_COVER',j,gco))
 out.append(chosen);Path('work/4924_fzero_complete_fiber_minor_covers_verified.json').write_text(json.dumps({'status':'WIP_POSITIVE_COMPLETE_SPLIT_FIBER_MINOR_COVERS','records':out,'expected':len(target),'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_LOCAL_COMPLETE_FIBER',j,'degree',g.degree(),'p',chosen['prime'],'at',chosen['root'],'197norms',time.monotonic()-st,flush=True)
report={'status':'PASS_ALL_NINE_FZERO_FINITE_FILTRATION_BASIS_EXCEPTION_COMPLETE_SPLIT_FIBER_MINOR_COVERS','records':out,'remaining_original_candidate_factor_count':len(bad),'remaining_squarefree_degree':good['squarefree_degree'],'generic_rank_upper_bounds_from_pinned_715_not_from_finite_field_zeros':True,'closed_AS_inference_requires_written_DVR_induction':True,'seconds':time.monotonic()-st};Path('work/4924_fzero_complete_fiber_minor_covers_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
