"""Positive full-norm local certificates for every finite Sunit exception.

The rank upper bounds are supplied by the independent exact generic replay.
Finite-field zeros are never used to assert a characteristic-zero upper bound.
"""
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly,nmod_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from finite_split_fiber_product import Product as PrimeProduct
from finite_quadratic_residue_product import QuadFinite,Product as QuadProduct,quadratic_pivot_certificate
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError

def verify_all_local_units(root,model,cover,closed,vertical,literal,generic):
 st=time.monotonic();K,Q,W,points,Qdata=[model[k]for k in ['K','Q','W','points','Qdata']];pc=K.context;allowed=[fmpq_mpoly(s,pc)for s in sorted(cover['allowedset'])];vmap={c['case_index']:c for c in vertical};records=literal['local_covers'];assert sorted(c['case_index']for c in records)==list(range(62))
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));table={int(j):tuple(v)for j,v in ref['filtration'].items()};quad_cert=quadratic_pivot_certificate();reports=[]
 for loc in records:
  ci=loc['case_index'];case=closed['cases'][ci]
  if loc['status']=='EXACT_KNOWN_OR_EXCLUDED_COMPONENT':
   assert case['kind']=='vertical'and vmap[ci]['u_degree']==0;reports.append({'case_index':ci,'status':'EXACT_KNOWN_OR_EXCLUDED_COMPONENT'});continue
  p=int(loc['prime']);tr=int(loc['t']);assert S.isprime(p)
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  q=fmpq_poly([fmpq(c)for c in case['q']]);factors=q.factor()[1];assert len(factors)==1 and factors[0][0].degree()==q.degree()and factors[0][1]==1
  qmod=nmod_poly([rat(c)for c in q.coeffs()],p);assert not qmod(tr)and qmod.derivative()(tr)
  def fiber(pol):
   du=max(0,int(pol.degrees()[0]));row=[0]*(du+1)
   for ex,co in pol.to_dict().items():row[int(ex[0])]=(row[int(ex[0])]+rat(co)*pow(tr,int(ex[1]),p))%p
   return nmod_poly(row,p)
  if case['kind']=='simple':
   ff,gg=fmpq_mpoly(case['f'],pc),fmpq_mpoly(case['g'],pc);fm,gm=fiber(ff),fiber(gg);assert fm.degree()==int(ff.degrees()[0])and gm.degree()==int(gg.degrees()[0]);gcd=fm.gcd(gm);assert gcd.degree()==1
   ur=int(-gcd[0]*pow(int(gcd[1]),-1,p))%p;assert ur==loc['u'];uroots=[ur];assert case['resultant_valuation']==1
  else:
   row=vmap[ci];hh=fmpq_mpoly(row['h'],pc);hmod=fiber(hh);assert hmod.degree()==row['u_degree'];roots=sorted((int(ur),int(m))for ur,m in hmod.roots());assert len(roots)==row['u_degree']and all(m==1 for ur,m in roots);uroots=[ur for ur,m in roots];assert uroots==loc['all_u_roots']
  def polmod(pol,ur):return sum(rat(c)*pow(ur,int(ex[0]),p)*pow(tr,int(ex[1]),p)for ex,c in pol.to_dict().items())%p
  assert all(polmod(h,ur)for h in allowed for ur in uroots)
  is_quad='quadratic_nonsquare'in loc;base=None
  if is_quad:
   delta=int(loc['quadratic_nonsquare']);assert pow(delta,(p-1)//2,p)==p-1;base=QuadFinite(p,delta)
  def ev(v,e):
   if isinstance(v,GaussianMultivariateFraction):
    value=(polmod(v.real,e[0])+e[1]*polmod(v.imag,e[0]))*pow(polmod(v.den,e[0]),-1,p)%p
    return base(value)if is_quad else value
   value=ev(v.a,e[:-1])+e[-1]*ev(v.b,e[:-1]);return value if is_quad else value%p
  embeddings=[]
  for ur in uroots:
   for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
    value=ev(Q.square,[ur,im])
    if is_quad:
     assert not value.b and value.a;rr=S.sqrt_mod(value.a,p,all_roots=True)
     if rr:roots=[base(int(v))for v in rr]
     else:
      rr=S.sqrt_mod(value.a*pow(base.delta,-1,p)%p,p,all_roots=True);assert len(rr)==2;roots=[base.pair(0,int(v))for v in rr]
    else:roots=list(map(int,S.sqrt_mod(value,p,all_roots=True)));assert len(roots)==2 and all(roots)
    embeddings.extend([ur,im,rr]for rr in roots)
  n=4*len(uroots);assert len(embeddings)==n
  encoded=[[ur,im,[v.a,v.b]if is_quad else v]for ur,im,v in embeddings]
  expected=([[loc['u'],im,v]for im,v in loc['embeddings']]if case['kind']=='simple'else loc['embeddings']);assert encoded==expected
  field=QuadProduct(base,n)if is_quad else PrimeProduct(p,n);image=lambda v:field.vec([ev(v,e)for e in embeddings]);pp=[[image(v)for v in row]for row in points];ww=[image(Q(v))for v in W]
  data={'representatives':{deg:[{word:image(co)for word,co in row.items()}for row in rows]for deg,rows in Qdata['representatives'].items()},'coordinates':{deg:[[image(co)for co in row]for row in rows]for deg,rows in Qdata['coordinates'].items()}};spaces={int(j):[pp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
  def unit(nn):
   if not nn:raise NonUnitPivotError('zero complete residue norm')
  method=quad_cert if is_quad else certify;result=method(ww,field,lambda v:v.v[0],p,spaces,pp,table,int(ref['full']),coordinate_data=data,unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
  assert result['basis_trace']==generic['finite_filtration']['basis_trace']and json.loads(json.dumps(result))==loc['finite_filtration'];assert norms==loc['all189_norms']and len(norms)==189 and all(norms)
  reports.append({'case_index':ci,'prime':p,'t':tr,'all_u_roots':uroots,'residue_field_degree':2 if is_quad else 1,'all_coefficient_embeddings':n,'all189_complete_norms_nonzero':True,'all150_generic_rank_upper_bounds_matched':True})
  print('SOURCE_BOUND_CLOSED_LOCAL_UNIT_PASS',ci,flush=True)
 assert len(reports)==62
 return {'status':'PASS_ALL62_FINITE_CLOSED_EXCEPTIONS_WITH_COMPLETE_NORMS','covers':reports,'positive_local_certificates':61,'known_or_excluded_components':1,'finite_field_zero_used_for_charzero_upper_bound':False,'seconds':time.monotonic()-st}
