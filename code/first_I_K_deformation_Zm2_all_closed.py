"""All closed Z=-2 K deformations, reciprocal local covers and exact AS exclusion."""
from pathlib import Path
import time,json,itertools,functools
import sympy as S
from flint import fmpq_poly,fmpq_mpoly,nmod_poly,fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product
from first_I_K_deformation_Z2_all_closed import build_homogeneous_K_point_model,Z2_flat_localization

def build_Zm2_flat_K_filtration(root):
 d=build_homogeneous_K_point_model(root);st=time.monotonic()
 F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in ['F','U','kk','ii','Q','points','coordinate_data','W','us']]
 F0=GaussianMultivariateFunctionField(us);U0=F0(us);ki=F0(-1+S.I);i0=F0(S.I);linear=kk+1-ii;quad=F.context.gens()[1]**2+2*F.context.gens()[1]+2
 def val(v,linear):
  if not v:return 1000000
  d=v.den;n=GaussianMultivariateFraction(F,v.real,v.imag,F.context.constant(1));out=0
  while not (rem:=divmod(d,quad)[1]):d=divmod(d,quad)[0];out-=1
  while True:
   q=n/linear
   if q.den.degrees()!=(0,0):break
   n=q;out+=1
   assert out<20
  return out
 def eval_poly(real,imag):
  def pol(q):return sum((F0(S.Rational(str(co)))*U0**int(ex[0])*ki**int(ex[1])for ex,co in q.to_dict().items()),F0.zero)
  return pol(real)+i0*pol(imag)
 def eval_base(v):
  assert val(v,linear)>=0
  d=v.den;power=0
  while not divmod(d,quad)[1]:d=divmod(d,quad)[0];power+=1
  onep=F.context.constant(1);n=GaussianMultivariateFraction(F,v.real,v.imag,onep);d=GaussianMultivariateFraction(F,v.den,F.context.constant(0),onep)
  if power:n=n/linear**power;d=d/linear**power
  assert n.den.degrees()==d.den.degrees()==(0,0)
  return eval_poly(n.real,n.imag)/eval_poly(d.real,d.imag)
 Q0=IteratedQuadraticAlgebra(F0,eval_base(Q.square));eta0=Q0.generator
 def spec(v):return Q0(eval_base(v.a))+eta0*Q0(eval_base(v.b))
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));oldtable={int(j):tuple(v)for j,v in ref['filtration'].items()};spaces={0:[]};charts={}
 for sj,ids in ref['ideal_point_subsets'].items():
  sj=int(sj)
  if sj==0:continue
  rows=[points[k]for k in ids];dim=len(rows)
  for cols in itertools.combinations(range(4),dim):
   aug=[[row[c]for c in cols]+[Q(int(i==j))for j in range(dim)]for i,row in enumerate(rows)]
   ee,ps=echelon(aug,2*dim,Q)
   if ps!=list(range(dim)):continue
   inv=[r[dim:]for r in ee];rr=[[sum((inv[i][j]*rows[j][c]for j in range(dim)),Q.zero)for c in range(4)]for i in range(dim)]
   if not all(val(v.a,linear)>=0 and val(v.b,linear)>=0 for row in rr for v in row):continue
   spaces[sj]=[[spec(v)for v in row]for row in rr];charts[sj]=list(cols);break
  else:raise AssertionError(('NO_REGULAR_GRASSMANNIAN_CHART',sj))
 print('ALL11_FLAT_LIMIT_SPACES_Zm2_READY',charts,time.monotonic()-st,flush=True)
 newpoints=[];table={}
 for sj,(smaller,letter,target)in oldtable.items():
  before=len(spaces[smaller]);chosen=None
  for row in spaces[sj]:
   ee,ps=echelon(spaces[smaller]+[row],4,Q0)
   if len(ps)==before+1:chosen=row;break
  assert chosen is not None;table[sj]=(smaller,len(newpoints),target);newpoints.append(chosen)
 print('ALL11_EDGE_GENERATORS_Zm2_READY',time.monotonic()-st,flush=True)
 ww=[Q0(eval_base(v))for v in W]
 data={'representatives':{deg:[{word:Q0(eval_base(co))for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q0(eval_base(co))for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
 p=1009;im=469
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def leaf(v,at):
  def pol(q):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in q.to_dict().items())%p
  return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
 for at in range(2,30):
  if at==4 or(4*at-1)%p==0:continue
  try:
   roots=S.sqrt_mod(leaf(Q0.square,at),p,all_roots=True)
   if not roots:continue
   eta=int(roots[0]);sample=lambda v:(leaf(v.a,at)+eta*leaf(v.b,at))%p
   assert all(any(sample(c)for c in pt)for pt in newpoints);break
  except(ZeroDivisionError,ValueError):continue
 else:raise AssertionError('NO_SAMPLE')
 print('Zm2_CHOSEN_SAMPLE',at,eta,time.monotonic()-st,flush=True)
 result=certify(ww,Q0,sample,p,spaces,newpoints,table,int(ref['full']),coordinate_data=data);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
 print('PASS_Zm2_GENERIC_AS_BY_FLAT_LIMIT_FILTRATION',len(norms),len(result['basis_trace']),time.monotonic()-st,flush=True)
 
 return locals()

def Zm2_flat_localization(model):
 loc=Z2_flat_localization(model);res=fmpq_poly([fmpq(c)for c in loc['residual_after_domain_coefficients']]);excluded=fmpq_poly([4,-17,4]);removed=fmpq_poly([1])
 while(g:=res.gcd(excluded)).degree()>0:res=res//g;removed*=g
 assert removed/removed.leading_coefficient()==excluded/excluded.leading_coefficient()
 loc['residual_after_domain_coefficients']=list(map(str,res.coeffs()))
 return loc

def verify_Zm2_flat_closed_locals(model,localization,literal):
 Q0,ww,data,spaces,newpoints,table,ref,generic=[model[n]for n in ['Q0','ww','data','spaces','newpoints','table','ref','result']]
 assert len(literal['cases'])==3
 res=fmpq_poly([fmpq(c)for c in localization['residual_after_domain_coefficients']]);covered=fmpq_poly([1]);reports=[]
 for loc in literal['cases']:
  q=fmpq_poly([fmpq(c)for c in loc['q_coefficients']]);qr=fmpq_poly(list(reversed(q.coeffs())))
  for f in [q,qr]:
   f=f/f.leading_coefficient();covered=covered*(f//covered.gcd(f))
  fs=q.factor()[1];assert len(fs)==1 and fs[0][0].degree()==q.degree() and q.degree()in[2,4] and fs[0][1]==1
  assert q.gcd(fmpq_poly([0,-1,0,1])*fmpq_poly([4,-17,4])).degree()==0
  p,at=int(loc['prime']),int(loc['u']);assert S.isprime(p)
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  qm=nmod_poly([rat(c)for c in q.coeffs()],p);assert qm.degree()==q.degree()and not qm(at)and qm.derivative()(at)
  def leaf(v,im):
   def pol(pp):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
   return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
  embeddings=[]
  for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
   roots=list(map(int,S.sqrt_mod(leaf(Q0.square,im),p,all_roots=True)));assert len(roots)==2 and all(roots);embeddings.extend((im,r)for r in roots)
  assert len(embeddings)==4 and list(map(list,embeddings))==loc['all_four_embeddings']
  def ev(v,e):
   if isinstance(v,GaussianMultivariateFraction):return leaf(v,e[0])
   return(ev(v.a,e)+e[1]*ev(v.b,e))%p
  Bp=Product(p,4);image=lambda v:Bp.vec([ev(v,e)for e in embeddings]);wps=[image(v)for v in ww];sps={j:[[image(v)for v in row]for row in rows]for j,rows in spaces.items()};pts=[[image(v)for v in row]for row in newpoints]
  # Lift the selected residue weights to actual characteristic-zero linear forms.
  for sj,(smaller,letter,target)in table.items():
   weights=loc['edge_weights'][str(sj)];assert len(weights)==len(spaces[sj])
   lifted=[sum((Q0(int(weights[j]))*spaces[sj][j][c]for j in range(len(weights))),Q0.zero)for c in range(4)]
   ee,ps=echelon(spaces[smaller]+[lifted],4,Q0);assert len(ps)==len(spaces[sj])==len(spaces[smaller])+1
   pts[letter]=[image(v)for v in lifted]
  dd={'representatives':{deg:[{word:image(c)for word,c in row.items()}for row in rows]for deg,rows in data['representatives'].items()},'coordinates':{deg:[[image(c)for c in row]for row in rows]for deg,rows in data['coordinates'].items()}}
  def unit(n):
   if not n:raise NonUnitPivotError('zero full four-embedding norm')
  out=certify(wps,Bp,lambda v:v.v[0],p,sps,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms')
  assert len(ns)==189 and all(ns)and ns==loc['all189_positive_norms']
  assert out['basis_trace']==generic['basis_trace']and out['ideal_dimensions']==generic['ideal_dimensions']and json.loads(json.dumps(out))==loc['finite_filtration']
  reports.append({'q_coefficients':list(map(str,q.coeffs())),'prime':p,'u':at,'all_four_embeddings':list(map(list,embeddings)),'all189_complete_norms_positive':True,'all150_generic_rank_bounds_matched':True,'edge_weights_lifted_to_char0_and_all_quotient_ranks_verified':True})
 assert covered==res
 return reports


def verify_Zm2_all_closed_K_deformation(root,literal):
 st=time.monotonic();model=build_Zm2_flat_K_filtration(root);loc=Zm2_flat_localization(model)
 assert loc==literal['localization']
 assert model['Q0'].square==model['F0'](6*S.I/5)*(model['F0'](model['us'])**2-1)
 assert json.loads(json.dumps(model['result']))==literal['generic_filtration']
 local=verify_Zm2_flat_closed_locals(model,loc,literal['closed_local_units'])
 cc=model['F0'].context;u,=cc.gens();assert 256*(u+1)**2-1600*u==64*(4*u*u-17*u+4)==256*(u-4)*(u-cc.constant(fmpq(1,4)))
 return {'status':'PASS_K_DEFORMATION_Z_MINUS2_ALL_CLOSED_AS_IFF_U_NOT_4_OR_QUARTER_AND_COMPLETE_CLASSES','generic_norms':189,'generic_rank_checks':150,'localization_degree':230,'localization_factors':29,'residual_irreducible_count':6,'reciprocal_local_case_count':3,'local_units':local,'AS_iff_on_allowed_h_unit_u_not_plus_minus_one':'u!=4 and u!=1/4','non_AS_at_4_and_quarter_uses_pinned_allclosed_discriminant_exclusion':True,'complete_isomorphism':'u prime equals u or 1/u','complete_classes':'u+1/u in A1 minus {-2,2,17/4}','automorphisms':'Gm','full_AS4_complete':False,'seconds':time.monotonic()-st}
