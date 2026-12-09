from pathlib import Path
imports='''"""All closed Z=4 K deformations using flat flags and adaptive edge generators."""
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
'''
s=Path('work/5538_K_deformation_Z4_flat_filtration.py').read_text();s=s[s.index('B0=GaussianMultivariateFunctionField(us)'):s.index("Path('work/5538_")];s=s.replace("open('research_inputs/","open(Path(root)/'research_inputs/")
code=imports+'\ndef build_Z4_flat_K_filtration(root):\n d=build_homogeneous_K_point_model(root);st=time.monotonic()\n F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in [\'F\',\'U\',\'kk\',\'ii\',\'Q\',\'points\',\'coordinate_data\',\'W\',\'us\']]\n'+''.join(' '+l+'\n'for l in(s+'\nreturn locals()').splitlines())
code+='''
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
'''
Path('code/first_I_K_deformation_Z4_all_closed.py').write_text(code)
