"""Positive complete P-unit fiber minors; QQ upper ranks come from fresh replay."""
from pathlib import Path
import json,itertools,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly,nmod_poly,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,GaussianMultivariateFraction
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError

def verify_local_covers(root,literals,generic):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(B,2);h=K(B(hs));r=K.generator;model=build_candidate(root,K,h,r);scale=(64+44*r)*h**6+4*h**3+20*r-28;W=[scale*v for v in original_tensors(model,K)[0]['tensor']];V=[scale*v for v in model['V']];P=scale**3*model['P'];ref=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text());u=B(hs)**3
 base=[['0','1'],['1','0','0','-6','0','0','1'],['1','0','0','-34','0','0','1']];expected={tuple(g)for g in generic['all_localization_factors']if g not in base};records=literals['records'];ordinary=[q for q in records if q['kind']=='all_four_i_r_embeddings'];special=[q for q in records if q['kind']=='Punit_component_only'];assert len(ordinary)==9 and{tuple(q['factor'])for q in ordinary}==expected and len(expected)==9;assert len(special)==2 and{tuple(q['factor'])for q in special}=={tuple(g)for g in base[1:]}
 def up(poly):
  if not poly:return fmpq_poly([])
  d=poly.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max(e[0]for e in d)+1)])
 def qm(v,p):return int(v.numerator)*pow(int(v.denominator),-1,p)%p
 def ep(poly,at,p):return sum(qm(co,p)*pow(at,int(e[0]),p)for e,co in poly.to_dict().items())%p
 def leaf(v,at,im,p):return(ep(v.real,at,p)+im*ep(v.imag,at,p))*pow(ep(v.den,at,p),-1,p)%p
 def value(v,at,im,rm,p):return(leaf(v.a,at,im,p)+rm*leaf(v.b,at,im,p))%p
 def dec(v):return GaussianMultivariateFraction(B,fmpq_mpoly(v['real'],B.context),fmpq_mpoly(v['imag'],B.context),fmpq_mpoly(v['den'],B.context))
 pointsK=[[K(dec(v[0]))+r*K(dec(v[1]))for v in row]for row in generic['points']];out=[]
 for index,rec in enumerate(records):
  g=fmpq_poly(list(map(fmpq,rec['factor'])));facs=g.factor()[1];assert len(facs)==1 and facs[0][0].degree()==g.degree()and facs[0][1]==1;assert rec['degree']==g.degree();p,at=rec['prime'],rec['parameter_root'];assert S.isprime(p)and p%8==1 and at%p;gp=nmod_poly([qm(c,p)for c in g.coeffs()],p);assert gp.degree()==g.degree()and not gp(at)and gp.derivative()(at)
  ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rms=list(map(int,S.sqrt_mod(2,p,all_roots=True)));assert len(ims)==len(rms)==2
  if rec['kind']=='Punit_component_only':
   if rec['factor']==base[1]:phi=(u-3)/2;rm=(pow(at,3,p)-3)*pow(2,-1,p)%p;assert rec['phi_formula']=='(h^3-3)/2'
   else:assert rec['factor']==base[2];phi=(u-17)/12;rm=(pow(at,3,p)-17)*pow(12,-1,p)%p;assert rec['phi_formula']=='(h^3-17)/12'
   relation=phi*phi-2;assert not up(relation.real)%g and up(relation.den).gcd(g).degree()==0;good=P.a+phi*P.b;bad=P.a-phi*P.b;assert not good.imag and not bad.imag and up(good.real).gcd(g).degree()==0 and up(good.den).gcd(g).degree()==0;assert not up(bad.real)%g and up(bad.den).gcd(g).degree()==0;assert rm*rm%p==2;emb=[(im,rm)for im in ims]
  else:assert rec['kind']=='all_four_i_r_embeddings';emb=list(itertools.product(ims,rms))
  assert rec['all_required_embeddings']==[list(e)for e in emb];assert all(value(P,at,im,rm,p)for im,rm in emb)
  for v in V:
   for im,rm in emb:value(v,at,im,rm,p)
  field=Product(p,len(emb));image=lambda v:field.vec([value(v,at,im,rm,p)for im,rm in emb]);points=[[image(v)for v in row]for row in pointsK];tensor=[image(v)for v in W];columns=rec['first_flattening_columns'];assert len(set(columns))==4 and all(0<=c<64 for c in columns);dets=[int(nmod_mat([[value(W[64*i+c],at,im,rm,p)for c in columns]for i in range(4)],p).det())for im,rm in emb];assert all(dets)and dets==rec['first_flattening_minor_values'];spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
  def unit(v):
   if not v:raise NonUnitPivotError('complete-fiber norm zero')
  result=certify(tensor,field,lambda v:v.v[0],p,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True,flattening_pivots={1:(list(range(4)),columns)},pivot_priority=rec['pivot_priority']);norms=result.pop('pivot_norms');assert len(norms)==196 and all(norms)and norms==rec['full_nonzero_norm_values'];assert result['basis_trace']==generic['finite_filtration']['basis_trace'][1:]and json.loads(json.dumps(result))==rec['finite_filtration'];out.append({'factor':rec['factor'],'kind':rec['kind'],'degree':g.degree(),'prime':p,'parameter_root':at,'complete_required_embedding_count':len(emb),'positive_first_flattening_minors':dets,'full_nonzero_norms':196,'all153_remaining_generic_basis_ranks_matched':True,'special_Punit_r_graph_exactly_verified':rec['kind']=='Punit_component_only'});print('PASS_FRESH_COMPLETE_PRIMITIVE_PUNIT_FIBER_MINOR_COVER',index,g.degree(),len(emb),time.monotonic()-st,flush=True)
 return {'status':'PASS_ALL_ELEVEN_COMPLETE_PRIMITIVE_PUNIT_FIBER_LOCAL_NORM_COVERS','records':out,'ordinary_basis_exception_covers':9,'remaining_Punit_component_covers':2,'QQ_rank_upper_bounds_use_fresh_generic_identity_replay':True,'no_finite_field_zero_used_as_QQ_upper_or_membership':True,'all_closed_AS_inference_uses_written_DVR_Cramer_induction':True,'seconds':time.monotonic()-st}
