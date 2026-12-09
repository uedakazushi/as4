from pathlib import Path
import sys,json,time,itertools,random
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(B,2);h=K(B(hs));r=K.generator;model=build_candidate(Path.cwd(),K,h,r);scale=(64+44*r)*h**6+4*h**3+20*r-28;W=[scale*v for v in original_tensors(model,K)[0]['tensor']];V=[scale*v for v in model['V']];P=scale**3*model['P'];record=json.load(open('work/4929_primitive_fzero_filtration_verified.json'));reference=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));generic=record['finite_filtration'];u=B(hs)**3
base=[['0','1'],['1','0','0','-6','0','0','1'],['1','0','0','-34','0','0','1']];target=[{'factor':g,'kind':'all_four_i_r_embeddings'}for g in record['all_localization_factors']if g not in base];assert len(target)==9
for g,phi in [(base[1],(u-3)/2),(base[2],(u-17)/12)]:
 def up(poly):
  d=poly.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max(e[0]for e in d)+1)]) if poly else fmpq_poly([])
 gg=fmpq_poly(list(map(fmpq,g)))
 relation=phi*phi-2;assert not up(relation.real)%gg and up(relation.den).gcd(gg).degree()==0
 good=P.a+phi*P.b;bad=P.a-phi*P.b;assert not good.imag and not bad.imag
 assert up(good.real).gcd(gg).degree()==0 and up(good.den).gcd(gg).degree()==0
 assert not up(bad.real)%gg and up(bad.den).gcd(gg).degree()==0
 target.append({'factor':g,'kind':'Punit_component_only','phi_formula':'(h^3-3)/2'if g==base[1]else'(h^3-17)/12','r_graph_relation_verified':True,'P_on_other_r_graph_identically_zero':True,'P_on_selected_r_graph_unit_in_exact_QQ_parameter_field':True})
def qm(v,p):return int(v.numerator)*pow(int(v.denominator),-1,p)%p
def eval_pol(poly,at,p):return sum(qm(co,p)*pow(at,int(e[0]),p)for e,co in poly.to_dict().items())%p
def leaf(v,at,im,p):return(eval_pol(v.real,at,p)+im*eval_pol(v.imag,at,p))*pow(eval_pol(v.den,at,p),-1,p)%p
def value(v,at,im,rm,p):return(leaf(v.a,at,im,p)+rm*leaf(v.b,at,im,p))%p
def decode_leaf(v):
 from exact_gaussian_multivariate_function import GaussianMultivariateFraction
 from flint import fmpq_mpoly
 return GaussianMultivariateFraction(B,fmpq_mpoly(v['real'],B.context),fmpq_mpoly(v['imag'],B.context),fmpq_mpoly(v['den'],B.context))
pointsK=[[K(decode_leaf(v[0]))+r*K(decode_leaf(v[1]))for v in row]for row in record['points']];out=[]
for index,task in enumerate(target):
 g=fmpq_poly(list(map(fmpq,task['factor'])));facs=g.factor()[1];assert len(facs)==1 and facs[0][0].degree()==g.degree()and facs[0][1]==1
 chosen=None
 for p in S.primerange(1009,10000):
  p=int(p)
  if p%8!=1:continue
  gp=nmod_poly([qm(c,p)for c in g.coeffs()],p)
  if gp.degree()!=g.degree():continue
  roots=sorted([-int(f[0])*pow(int(f[1]),-1,p)%p for f,e in gp.factor()[1]if f.degree()==1 and e==1])
  ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rms=list(map(int,S.sqrt_mod(2,p,all_roots=True)))
  for at in roots:
   if not at:continue
   if task['kind']=='Punit_component_only':
    rm=(pow(at,3,p)-(3 if task['phi_formula']=='(h^3-3)/2'else 17))*pow(2 if task['phi_formula']=='(h^3-3)/2'else 12,-1,p)%p;assert rm*rm%p==2;emb=[(im,rm)for im in ims]
   else:emb=list(itertools.product(ims,rms))
   try:
    assert all(value(P,at,im,rm,p)for im,rm in emb)
    for v in V:
     for im,rm in emb:value(v,at,im,rm,p)
    field=Product(p,len(emb));image=lambda v:field.vec([value(v,at,im,rm,p)for im,rm in emb]);points=[[image(v)for v in row]for row in pointsK];tensor=[image(v)for v in W]
   except (ZeroDivisionError,AssertionError):continue
   matrices=[[[value(W[64*i+c],at,im,rm,p)for c in range(64)]for i in range(4)]for im,rm in emb];assert all(nmod_mat(m,p).rank()==4 for m in matrices)
   rng=random.Random(0);columns=None
   for trial in range(10000):
    cc=sorted(rng.sample(range(64),4));dets=[int(nmod_mat([[row[c]for c in cc]for row in m],p).det())for m in matrices]
    if all(dets):columns=cc;break
   assert columns,('NO_COMMON_FIRST_FLAT_MINOR',index,p,at)
   spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
   def unit(v):
    if not v:raise NonUnitPivotError('complete-fiber norm zero')
   for priority in ['lex','reverse','swap_first_two']:
    try:
     result=certify(tensor,field,lambda v:v.v[0],p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True,flattening_pivots={1:(list(range(4)),columns)},pivot_priority=priority);norms=result.pop('pivot_norms');assert len(norms)==196 and all(norms)and result['basis_trace']==generic['basis_trace'][1:];chosen=dict(task,degree=g.degree(),prime=p,parameter_root=at,all_required_embeddings=[list(e)for e in emb],first_flattening_columns=columns,first_flattening_minor_values=dets,pivot_priority=priority,full_nonzero_norm_values=norms,finite_filtration=result,all153_remaining_generic_basis_ranks_matched=True);break
    except (NonUnitPivotError,ZeroDivisionError,AssertionError)as exc:print('NO_CERTIFICATE_PRIORITY',index,priority,type(exc).__name__,str(exc)[:80],flush=True)
   assert chosen,('STRUCTURAL_MINOR_FAILURE_INVESTIGATE_BEFORE_MORE_PRIMES',index,p,at)
   break
  if chosen:break
 assert chosen,('NO_GOOD_SPLIT_SAMPLE',index)
 out.append(chosen);Path('work/4931_primitive_fzero_all_closed_local_covers_verified.json').write_text(json.dumps({'status':'WIP_PRIMITIVE_FZERO_POSITIVE_COMPLETE_PUNIT_FIBER_COVERS','expected':len(target),'records':out,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_PRIMITIVE_COMPLETE_PUNIT_FIBER',index,task['kind'],g.degree(),p,at,'196norms',time.monotonic()-st,flush=True)
report={'status':'PASS_ALL_ELEVEN_PRIMITIVE_FZERO_COMPLETE_PUNIT_FIBER_COVERS','records':out,'generic_D_squarefree_degree':record['squarefree_D_degree'],'generic_D_factor_count':record['factor_count'],'nine_generic_basis_factor_covers':9,'two_remaining_sextic_Punit_component_covers':2,'generic_rank_upper_bounds_require_fresh_primitive_QQ_replay':True,'allclosed_AS_inference_requires_written_DVR_induction_and_explicit_P_factorization':True,'seconds':time.monotonic()-st};Path('work/4931_primitive_fzero_all_closed_local_covers_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
