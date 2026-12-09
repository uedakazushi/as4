"""Actual full candidate algebra at both roots of an irreducible quadratic coefficient polynomial."""
import functools,itertools,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat

def verify_quadratic_coefficient_finite_algebra(source,literal,expected_length,expected_geom,return_algebra=False):
 st=time.monotonic();minimal=fmpq_poly([fmpq(c) for c in literal['coefficient_minimal_polynomial']]);d=int(minimal.degree());assert d==2;T=fmpq_poly([0,1]);symbol=S.Symbol('n');assert S.Poly(sum(S.Rational(str(c))*symbol**j for j,c in enumerate(minimal.coeffs())),symbol).is_irreducible;assert minimal.gcd((T*T-1)*(T-3)).degree()==0
 N=24;dim=d*N
 def matrix(raw):assert len(raw)==dim and all(len(row)==dim for row in raw);return fmpq_mat([[fmpq(c) for c in row] for row in raw])
 M=[matrix(a) for a in literal['multiplication_matrices']];assert len(M)==8;NS=matrix(literal['n_scalar_matrix']);unit=fmpq_mat([[fmpq(c)] for c in literal['unit_vector']]);assert unit.nrows()==dim;I=fmpq_mat(dim,dim)
 for j in range(dim):I[j,j]=1
 Z=fmpq_mat(dim,dim);value=fmpq_mat(dim,dim)
 for c in reversed(minimal.coeffs()):value=value*NS+c*I
 assert value==Z;assert all(M[i]*M[j]==M[j]*M[i] for i,j in itertools.combinations(range(8),2));assert all(NS*m==m*NS for m in M)
 @functools.cache
 def vector(ex):
  if not any(ex):return unit
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return ([NS]+M)[j]*vector(tuple(pre))
 @functools.cache
 def monomial(ex):
  if not any(ex):return I
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return M[j]*monomial(tuple(pre))
 basis=[tuple(ex) for ex in literal['basis_monomials']];assert len(basis)==len(set(basis))==N;assert all(len(ex)==8 and min(ex)>=0 and sum(ex)<=3 for ex in basis);basisM=[monomial(ex) for ex in basis];QB=[]
 for j,(ex,BM) in enumerate(zip(basis,basisM)):
  assert vector((0,)+ex)==fmpq_mat([[int(k==d*j)] for k in range(dim)]);assert vector((1,)+ex)==fmpq_mat([[int(k==d*j+1)] for k in range(dim)]);QB.extend([BM,NS*BM])
 unit_operator=fmpq_mat(dim,dim)
 for j,BM in enumerate(QB):unit_operator=unit_operator+unit[j,0]*BM
 assert unit_operator==I
 chart=literal['chart'];assert chart in [0,1];ctx=source['context'];ng,*W=ctx.gens();sub=[ng]+W[:8]+[W[8]-chart*W[0]]
 def specialize(poly):
  field={}
  for ex,c in poly.compose(*sub).to_dict().items():field[ex[1:9]]=field.get(ex[1:9],fmpq_poly([]))+c*T**ex[0]
  out={}
  for ex,p in field.items():
   p=p%minimal
   for j,c in enumerate(p.coeffs()):
    if c:out[(j,)+ex]=c
  return out
 polys=[specialize(p) for p in source['Q']+source['Pf']];P=specialize(source['P']);exps=sorted({ex for row in polys for ex in row});A=fmpq_mat([[row.get(ex,0) for ex in exps] for row in polys]);V=fmpq_mat([[vector(ex)[j,0] for j in range(dim)] for ex in exps]);assert A*V==fmpq_mat(510,dim)
 pvector=fmpq_mat(dim,1)
 for ex,c in P.items():pvector=pvector+c*vector(ex)
 PM=fmpq_mat(dim,dim)
 for j,BM in enumerate(QB):PM=PM+pvector[j,0]*BM
 assert PM*unit==pvector;cp=PM.charpoly();assert list(map(str,cp.coeffs()))==literal['P_characteristic_polynomial'];valuation=next(j for j,c in enumerate(cp.coeffs()) if c);zero=T**valuation;other=cp//zero;g,u,v=zero.xgcd(other);assert g==fmpq_poly([1]) and u*zero+v*other==g;E=fmpq_mat(dim,dim)
 for c in reversed((u*zero).coeffs()):E=E*PM+c*I
 assert E==matrix(literal['Punit_idempotent']) and E*E==E;length=int(E.rank());assert length==d*expected_length
 projected=[E*BM for BM in QB];left=fmpq_mat([[B[i,j] for i in range(dim) for j in range(dim)] for B in projected]);right=fmpq_mat([[B[j,i] for B in QB] for i in range(dim) for j in range(dim)]);gram=left*right;geom=int(gram.rank());assert geom==d*expected_geom
 report={'coefficient_minimal_polynomial':literal['coefficient_minimal_polynomial'],'per_closed_coefficient_model_length':24,'per_closed_coefficient_Punit_length':expected_length,'per_closed_coefficient_Punit_geometric_points':expected_geom,'QQ_regular_representation_dimension':dim,'n_scalar_minimal_polynomial_zero':True,'commuting_and_full_QQ_cyclic_representation':True,'all510_original_operator_relations_zero':True,'fresh_P_characteristic_polynomial_and_CRT_idempotent':True,'fresh_trace_form_geometric_rank':geom,'scheme_exhaustion_uses_full_projective_model_length24':True,'seconds':time.monotonic()-st};print('PASS_QUADRATIC_COEFFICIENT_FULL_ORIGINAL_FINITE_ALGEBRA',literal['coefficient_minimal_polynomial'],expected_length,expected_geom,report['seconds'],flush=True)
 if return_algebra:return report,{'M':M,'n_scalar':NS,'Punit':E,'P_matrix':PM,'unit':unit,'basis_QQ_matrices':QB,'dimension':dim}
 return report
