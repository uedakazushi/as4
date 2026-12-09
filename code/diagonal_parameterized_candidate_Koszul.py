"""Complete reduced coordinates and finite Koszul filtrations over quadratic coefficient conjugates."""
import functools,json,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat
from exact_gaussian_number_field import Wrapped
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,decode,full_norm
from diagonal_parameterized_candidate_field import simplify_parameterized_candidate,original_parameterized_algebra
from apolar_native_quadratic_filtration import certify

def verify_parameterized_candidate_Koszul(root,source,rec,literals,expected_geom,ref):
 st=time.monotonic();T=fmpq_poly([0,1]);G=fmpq_poly([fmpq(c) for c in rec['squarefree_polynomial']]);minimal=fmpq_poly([fmpq(c) for c in rec['coefficient_minimal_polynomial']]);d=int(minimal.degree());assert d==2 and G.degree()==d*expected_geom;assert G.leading_coefficient()==1 and G.gcd(G.derivative()).degree()==0;n=fmpq_poly([fmpq(c) for c in rec['n_coordinate']]);W=[fmpq_poly([fmpq(c) for c in p]) for p in rec['W_coordinates']];assert len(W)==8 and rec['chart']==0;values=[n]+W
 def compose(p,at):
  out=fmpq_poly([])
  for c in reversed(p.coeffs()):out=(out*at+c)%G
  return out
 assert not compose(minimal,n);weights=rec['separating_weights_n_and_W8'];assert (fmpq_poly([rec['separating_shift']])+sum((c*p for c,p in zip(weights,values)),fmpq_poly([]))-T)%G==fmpq_poly([])
 @functools.cache
 def n_power(k):return T**k%minimal
 def specialize(p):
  out={}
  for ex,c in p.to_dict().items():
   for k,co in enumerate(n_power(ex[0]).coeffs()):
    key=(k,)+ex[1:9];out[key]=out.get(key,fmpq(0))+c*co
  return {ex:c for ex,c in out.items() if c}
 @functools.cache
 def monomial(ex):
  if not any(ex):return fmpq_poly([1])
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return (values[j]*monomial(tuple(pre)))%G
 polys=[specialize(p) for p in source['Q']+source['Pf']];exps=sorted({ex for row in polys for ex in row});A=fmpq_mat([[row.get(ex,0) for ex in exps] for row in polys]);B=fmpq_mat([[monomial(ex)[j] for j in range(G.degree())] for ex in exps]);assert A*B==fmpq_mat(510,G.degree());P=sum((c*monomial(ex) for ex,c in specialize(source['P']).items()),fmpq_poly([]))%G;assert P.gcd(G).degree()==0
 sym=S.Symbol('T');product=S.Poly(1,sym,extension=S.I)
 for fac in rec['Gaussian_factors']:
  h=S.Poly(sum((S.Rational(a)+S.I*S.Rational(b))*sym**j for j,(a,b) in enumerate(fac['coefficients'])),sym,extension=S.I);assert h.LC()==1 and h.degree()==fac['degree'] and h.is_irreducible;product*=h
 assert S.expand(product.as_expr()-sum(S.Rational(str(c))*sym**j for j,c in enumerate(G.coeffs())))==0
 print('PASS_PARAMETERIZED_ORIGINAL_REDUCED_COORDINATES',rec['label'],int(G.degree()),len(exps),time.monotonic()-st,flush=True);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());fields=[]
 for fi,fac in enumerate(rec['Gaussian_factors']):
  lit=next(r for r in literals if r['label']==rec['label'] and r['Gaussian_factor']==fi);assert lit['status']=='EXACT_PARAMETERIZED_CLOSED_CANDIDATE_FINITE_KOSZUL_FILTRATION';K,nn,ww,data=simplify_parameterized_candidate(rec,fac);assert data==lit['field'];F=Wrapped(K);model=original_parameterized_algebra(K,nn,ww,source,family);square=None if lit['auxiliary_square'] is None else decode(lit['auxiliary_square'],F);Q=F if square is None else IteratedQuadraticAlgebra(F,square)
  if square is not None:assert full_norm(square)
  points=[[decode(c,Q) for c in row] for row in lit['points']];prime,imod,at,qm=lit['embedding'];assert S.isprime(prime) and (imod*imod+1)%prime==0
  def sb(a):return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,ex[0],prime)*pow(imod,ex[1],prime) for ex,c in F(a).p.to_dict().items())%prime
  assert sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,ex[0],prime)*pow(imod,ex[1],prime) for ex,c in K.h.to_dict().items())%prime==0
  if square is not None:assert (qm*qm-sb(square))%prime==0
  def sample(a):return sb(a) if Q is F else (sb(a.a)+qm*sb(a.b))%prime
  spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()};result=certify([Q(F(c)) for c in model['tensor']],Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197 and all(full_norm(v) for v in norms);fields.append({'Gaussian_factor':fi,'degree_over_Qi':K.m,'original_Punit_and_all15_boundary_Pfaffians':True,'all_three_original_linear_conditions':True,'all256_original_twisted_cyclic_coefficients':True,'finite_filtration':result,'full_recursive_QQ_unit_norms':197});print('PASS_PARAMETERIZED_CLOSED_CANDIDATE_FINITE_KOSZUL',rec['label'],fi,time.monotonic()-st,flush=True)
 assert sum(f['degree_over_Qi'] for f in fields)==d*expected_geom
 return {'label':rec['label'],'joint_geometric_candidates':int(G.degree()),'all510_original_remainders_zero':True,'P_unit_gcd':True,'n_minimal_polynomial_zero':True,'separating_coordinate_identity':True,'Gaussian_factors_irreducible_and_product_verified':True,'finite_filtration_records':fields,'all_geometric_candidates_Koszul_AS':True,'seconds':time.monotonic()-st}
