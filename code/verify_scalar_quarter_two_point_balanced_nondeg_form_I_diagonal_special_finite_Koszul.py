"""Fresh exact closed-candidate coordinates and finite apolar Koszul filtrations."""
from pathlib import Path
import sys,json,gzip,hashlib,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
from exact_gaussian_number_field import Field,Wrapped,simplify,CTX,tt,ii,Z,O
from diagonal_closed_candidate_algebra import original_algebra
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_special_finite_Koszul';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
parent=json.loads((ROOT/inp['candidate_certificate']).read_text());assert parent['status']=='PASS_FIVE_CLOSED_DIAGONAL_ORIGINAL_CANDIDATE_SCHEMES_COUNTS_AND_LOCAL_LENGTHS'
source=fresh_diagonal_sources(ROOT);family=json.loads((ROOT/inp['family_input']).read_text());reduced=json.loads(gzip.decompress((ROOT/inp['reduced_coordinates']).read_bytes()));literals=json.loads(gzip.decompress((ROOT/inp['filtration_literals']).read_bytes()));ref=json.loads((ROOT/inp['filtration_table']).read_text());T=S.Symbol('T');out=[];coordinate_reports=[]
for rec in reduced:
 n=fmpq(rec['n']);G=fmpq_poly([fmpq(c) for c in rec['squarefree_polynomial']]);W=[fmpq_poly([fmpq(c) for c in p]) for p in rec['W_coordinates']];assert G.leading_coefficient()==1 and G.gcd(G.derivative()).degree()==0
 @functools.cache
 def monomial(ex):
  if not any(ex):return fmpq_poly([1])
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return (W[j]*monomial(tuple(pre)))%G
 def affine(p):
  dd={}
  for ex,c in p.to_dict().items():dd[ex[1:9]]=dd.get(ex[1:9],fmpq(0))+c*n**int(ex[0])
  return {ex:c for ex,c in dd.items() if c}
 polys=[affine(p) for p in source['Q']+source['Pf']];exps=sorted({ex for p in polys for ex in p});A=fmpq_mat([[p.get(ex,0) for ex in exps] for p in polys]);B=fmpq_mat([[monomial(ex)[j] for j in range(G.degree())] for ex in exps]);assert A*B==fmpq_mat(510,G.degree())
 PP=sum((c*monomial(ex) for ex,c in affine(source['P']).items()),fmpq_poly([]))%G;assert PP.gcd(G).degree()==0
 sep=inp['separating_elements'][rec['n']];assert (fmpq_poly([sep['shift_on_Punit']])+sum((c*p for c,p in zip(sep['linear_coefficients'],W)),fmpq_poly([]))-fmpq_poly([0,1]))%G==fmpq_poly([])
 assert G.degree()==inp['geometric_counts'][rec['n']];product=S.Poly(1,T,extension=S.I)
 for fac in rec['Gaussian_factors']:
  h=S.Poly(sum((S.Rational(a)+S.I*S.Rational(b))*T**k for k,(a,b) in enumerate(fac['coefficients'])),T,extension=S.I);assert h.LC()==1 and h.degree()==fac['degree'] and h.is_irreducible;product*=h
 assert S.expand(product.as_expr()-sum(S.Rational(str(c))*T**k for k,c in enumerate(G.coeffs())))==0
 coordinate_reports.append({'n':rec['n'],'geometric_count':int(G.degree()),'all510_original_relations_zero':True,'P_unit':True,'separating_element_identity':True,'Gaussian_factor_degrees':[f['degree'] for f in rec['Gaussian_factors']]})
 print('PASS_ALL_GEOMETRIC_CLOSED_CANDIDATE_COORDINATES',rec['n'],time.monotonic()-st,flush=True)
 for fi,fac in enumerate(rec['Gaussian_factors']):
  lit=next((r for r in literals if r['n']==rec['n'] and r['factor']==fi),None)
  if lit is None:continue
  if rec['n']=='7':
   simple=S.Poly(1,T,extension=S.I)
   for factor in sep['factors']:
    if factor['local_length']==1:simple*=S.Poly(sum(S.Rational(c)*T**k for k,c in enumerate(factor['coefficients'])),T,extension=S.I)
   h=S.Poly(sum((S.Rational(a)+S.I*S.Rational(b))*T**k for k,(a,b) in enumerate(fac['coefficients'])),T,extension=S.I)
   assert (simple.rem(h).is_zero and h.degree()==4) if fi==2 else h.degree()==2
  K,coords,data=simplify(rec,fac);assert data==lit['field'];F=Wrapped(K);C,frame,R,tensor=original_algebra(rec,K,coords,source,family)
  @functools.cache
  def pf(ix):
   if not ix:return O
   return sum(((-1 if j%2==0 else 1)*K.mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])) for j in range(1,len(ix))),Z)
  P=pf(tuple(range(6)));assert P and K.regular(P).det()
  square=F(K.poly([fmpq(c) for c in lit['point_quadratic_square']]));collapsed=not square
  if collapsed:assert rec['n']=='7' and fi in [0,1]
  Q=F if collapsed else NativeQuadraticFunctionField(F,square)
  def decode(v):
   a=F(K.poly([fmpq(c) for c in v[0]]));b=F(K.poly([fmpq(c) for c in v[1]]))
   if collapsed:assert not b;return a
   return Q(a)+Q.generator*Q(b)
  points=[[decode(c) for c in row] for row in lit['points']];prime,imod,at,qm=lit['embedding'];assert (imod*imod+1)%prime==0
  def sample_base(a):
   a=F(a);return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in a.p.to_dict().items())%prime
  # Check h before reducing it in the number field.
  assert sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in K.h.to_dict().items())%prime==0
  assert (qm*qm-sample_base(square))%prime==0
  def sample(a):return sample_base(a) if collapsed else (sample_base(a.a)+qm*sample_base(a.b))%prime
  spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()}
  result=certify([Q(F(c)) for c in tensor],Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197 and all(norms)
  out.append({'n':rec['n'],'Gaussian_factor':fi,'degree_over_Qi':K.m,'all256_original_twisted_cyclic_coefficients':True,'original_principal_Pf_nonzero':True,'finite_filtration':result,'unit_pivot_norms':len(norms),'collapsed_filtration_over_base_field':collapsed});print('PASS_CLOSED_FINITE_KOSZUL_FILTRATION',rec['n'],fi,time.monotonic()-st,flush=True)
assert len(out)==14
counts={n:sum(r['degree_over_Qi'] for r in out if r['n']==n) for n in inp['geometric_counts']};assert counts=={'0':12,'2':12,'-2':12,'5/3':8,'7':8}
report={'status':'PASS_FIVE_CLOSED_DIAGONAL_ALL_GEOMETRIC_CANDIDATES_KOSZUL_AS_BY_FINITE_FILTRATION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'fresh_geometric_coordinate_reports':coordinate_reports,'finite_filtration_records':out,'certified_AS_geometric_candidates':counts,'n7_four_double_candidate_AS_status':'ALL_FOUR_KOSZUL_AS_VERIFIED_OVER_BASE_FIELDS','new_isomorphism_counts_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
