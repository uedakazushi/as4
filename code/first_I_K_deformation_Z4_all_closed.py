"""All closed Z=4 K deformations using flat flags and adaptive edge generators."""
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

def build_Z4_flat_K_filtration(root):
 d=build_homogeneous_K_point_model(root);st=time.monotonic()
 F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in ['F','U','kk','ii','Q','points','coordinate_data','W','us']]
 B0=GaussianMultivariateFunctionField(us);F0=IteratedQuadraticAlgebra(B0,2);U0=F0(B0(us));ki=2+F0.generator;i0=F0(B0(S.I));beta=F.context.gens()[1]**2-4*F.context.gens()[1]+2
 def is_regular(v):return bool(divmod(v.den,beta)[1])
 def eval_base(v):
  assert is_regular(v)
  def pol(q):return sum((F0(B0(S.Rational(str(co))))*U0**int(ex[0])*ki**int(ex[1])for ex,co in q.to_dict().items()),F0.zero)
  return(pol(v.real)+i0*pol(v.imag))/pol(v.den)
 assert not eval_base(Q.square)
 Q0=F0
 def spec(v):return eval_base(v.a)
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
   if not all(is_regular(v.a) and is_regular(v.b) for row in rr for v in row):continue
   spaces[sj]=[[spec(v)for v in row]for row in rr];charts[sj]=list(cols);break
  else:raise AssertionError(('NO_REGULAR_GRASSMANNIAN_CHART',sj))
 print('ALL11_FLAT_LIMIT_SPACES_Z4_READY',charts,time.monotonic()-st,flush=True)
 newpoints=[];table={}
 for sj,(smaller,letter,target)in oldtable.items():
  before=len(spaces[smaller]);chosen=None
  for row in spaces[sj]:
   ee,ps=echelon(spaces[smaller]+[row],4,Q0)
   if len(ps)==before+1:chosen=row;break
  assert chosen is not None;table[sj]=(smaller,len(newpoints),target);newpoints.append(chosen)
 print('ALL11_EDGE_GENERATORS_Z4_READY',time.monotonic()-st,flush=True)
 ww=[Q0(eval_base(v))for v in W]
 data={'representatives':{deg:[{word:Q0(eval_base(co))for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q0(eval_base(co))for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
 p=1009;im=469
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def leaf(v,at):
  def pol(q):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in q.to_dict().items())%p
  return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
 for at in range(2,30):
  try:
   roots=S.sqrt_mod(leaf(Q0.square,at),p,all_roots=True)
   if not roots:continue
   eta=int(roots[0]);sample=lambda v:(leaf(v.a,at)+eta*leaf(v.b,at))%p
   assert all(any(sample(c)for c in pt)for pt in newpoints);break
  except(ZeroDivisionError,ValueError):continue
 else:raise AssertionError('NO_SAMPLE')
 print('Z4_CHOSEN_SAMPLE',at,eta,time.monotonic()-st,flush=True)
 result=certify(ww,Q0,sample,p,spaces,newpoints,table,int(ref['full']),coordinate_data=data);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
 print('PASS_Z4_GENERIC_AS_BY_FLAT_LIMIT_FILTRATION',len(norms),len(result['basis_trace']),time.monotonic()-st,flush=True)
 
 return locals()

def verify_Z4_flat_closed_locals(model,localization,literal):
 Q0,ww,data,spaces,newpoints,table,ref,generic=[model[n]for n in ['Q0','ww','data','spaces','newpoints','table','ref','result']]
 assert len(literal['cases'])==2
 res=fmpq_poly([fmpq(c)for c in localization['residual_after_domain_coefficients']]);product=fmpq_poly([1]);reports=[]
 for loc in literal['cases']:
  q=fmpq_poly([fmpq(c)for c in loc['q_coefficients']]);product*=q
  fs=q.factor()[1];assert len(fs)==1 and fs[0][0].degree()==4 and fs[0][1]==1
  assert q.gcd(fmpq_poly([0,-1,0,1])).degree()==0
  p,at=int(loc['prime']),int(loc['u']);assert S.isprime(p)
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  qm=nmod_poly([rat(c)for c in q.coeffs()],p);assert not qm(at)and qm.derivative()(at)
  def leaf(v,im):
   def pol(pp):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
   return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
  embeddings=[]
  for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
   roots=list(map(int,S.sqrt_mod(2,p,all_roots=True)));assert len(roots)==2 and all(roots);embeddings.extend((im,r)for r in roots)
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
 assert product==res
 return reports

def verify_Z4_all_closed_K_deformation(root,literal):
 st=time.monotonic();model=build_Z4_flat_K_filtration(root);loc=Z2_flat_localization(model)
 assert loc==literal['localization'] and model['Q0'].square==model['B0'](2)
 assert json.loads(json.dumps(model['result']))==literal['generic_filtration']
 locals_report=verify_Z4_flat_closed_locals(model,loc,literal['closed_local_units'])
 return {'status':'PASS_K_DEFORMATION_Z4_ALL_CLOSED_KOSZUL_AS_WITH_ADAPTIVE_EDGES_AND_COMPLETE_CLASSES','generic_norms':189,'generic_rank_checks':150,'localization_degree':125,'localization_factors':13,'reciprocal_residual_degrees':[4,4],'local_units':locals_report,'all_closed_AS_on_h_unit_u_not_plus_minus_one':True,'complete_isomorphism':'u prime equals u or 1/u','complete_classes':'u+1/u in A1 minus {-2,2}','automorphisms':'Gm','nonisomorphic_to_Z2_family':True,'full_AS4_complete':False,'seconds':time.monotonic()-st}
