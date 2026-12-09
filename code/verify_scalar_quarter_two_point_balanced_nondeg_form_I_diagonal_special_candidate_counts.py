"""Literal finite QQ algebras, Punit idempotents, trace radicals and geometric local lengths."""
from pathlib import Path
import functools,gzip,hashlib,itertools,json,sys,time
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_original_sources import fresh_diagonal_sources
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_special_candidate_counts';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
def read(key):
 p=ROOT/inp[key];return json.loads(gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_text())
parent=read('compactification_certificate');assert parent['status']=='PASS_ALLCLOSED_DIAGONAL_FINITE_FLAT_CANDIDATE_COMPACTIFICATION_AND_EXHAUSTION';assert parent['projective_commutative_candidate_model_finite_flat_degree']==24
source=fresh_diagonal_sources(ROOT);separators={r['n']:r for r in read('separating_elements')};N=24;records=[]
def specialize(poly,at):
 dd={}
 for ex,c in poly.to_dict().items():dd[ex[1:]]=dd.get(ex[1:],fmpq(0))+c*at**int(ex[0])
 return {ex:c for ex,c in dd.items()if c}
def matrix(raw):
 assert len(raw)==N and all(len(row)==N for row in raw);return fmpq_mat([[fmpq(c)for c in row]for row in raw])
I=fmpq_mat(N,N)
for j in range(N):I[j,j]=1
Z=fmpq_mat(N,N);t=fmpq_poly([0,1]);nn=S.Symbol('z')
for value,key,expected_length,expected_geom in [('0','zero',12,12),('2','two',12,12),('5/3','five_thirds',8,8),('7','seven',12,8),('-2','minus_two',12,12)]:
 literal=read('literal_'+key);assert literal['n']==value;basis=[tuple(ex)for ex in literal['basis_monomials']];assert len(basis)==len(set(basis))==N and all(len(ex)==8 and min(ex)>=0 and sum(ex)<=3 for ex in basis);M=[matrix(a)for a in literal['multiplication_matrices']];assert len(M)==8;unit=fmpq_mat([[fmpq(c)]for c in literal['unit_vector']]);assert unit.nrows()==N and unit.ncols()==1
 assert all(M[i]*M[j]==M[j]*M[i]for i,j in itertools.combinations(range(8),2))
 @functools.cache
 def vector(ex):
  if not any(ex):return unit
  j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;return M[j]*vector(tuple(pre))
 @functools.cache
 def monomial(ex):
  if not any(ex):return I
  j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;return M[j]*monomial(tuple(pre))
 for j,ex in enumerate(basis):assert vector(ex)==fmpq_mat([[int(k==j)]for k in range(N)])
 basisM=[monomial(ex)for ex in basis];unit_matrix=fmpq_mat(N,N)
 for j,B in enumerate(basisM):unit_matrix=unit_matrix+unit[j,0]*B
 assert unit_matrix==I
 at=fmpq(value);Q=[specialize(p,at)for p in source['Q']];F=[specialize(p,at)for p in source['Pf']];P=specialize(source['P'],at);polys=[]
 for p in Q+F:
  row={}
  for ex,c in p.items():row[ex[:8]]=row.get(ex[:8],fmpq(0))+c
  polys.append({ex:c for ex,c in row.items()if c})
 exponents=sorted({ex for p in polys for ex in p});C=fmpq_mat([[p.get(ex,fmpq(0))for ex in exponents]for p in polys]);V=fmpq_mat([[vector(ex)[j,0]for j in range(N)]for ex in exponents]);assert C*V==fmpq_mat(510,N),('ORIGINAL_Q_OR_PF_UNIT_VECTOR_NONZERO',value)
 # Commutativity and the cyclic basis upgrade unit-vector zero to the full operator identity.
 pvector=fmpq_mat(N,1)
 for ex,c in P.items():pvector=pvector+c*vector(ex[:8])
 PM=fmpq_mat(N,N)
 for j,B in enumerate(basisM):PM=PM+pvector[j,0]*B
 cp=PM.charpoly();assert list(map(str,cp.coeffs()))==literal['P_characteristic_polynomial'];valuation=next(j for j,c in enumerate(cp.coeffs())if c);T=t**valuation;G=cp//T;g,u,v=T.xgcd(G);assert g==fmpq_poly([1])and u*T+v*G==g
 def eval_P(poly):
  B=fmpq_mat(N,N)
  for c in reversed(poly.coeffs()):B=B*PM+c*I
  return B
 E=eval_P(u*T);assert E==matrix(literal['Punit_idempotent']);assert E*E==E and E*PM==PM*E;_,length=E.rref();assert sum(E[j,j]for j in range(N))==length==expected_length
 def trace_gram(projector):
  projected=[projector*B for B in basisM];left=fmpq_mat([[B[i,j]for i in range(N)for j in range(N)]for B in projected]);right=fmpq_mat([[B[j,i]for B in basisM]for i in range(N)for j in range(N)]);return left*right
 Gram=trace_gram(E);_,geom=Gram.rref();assert geom==expected_geom;allGram=trace_gram(I);_,total_geom=allGram.rref()
 sep=separators[value];L=sep['shift_on_Punit']*E
 for c,B in zip(sep['linear_coefficients'],M):L=L+c*(E*B)
 char=L.charpoly();zero_mult=next(j for j,c in enumerate(char.coeffs())if c);assert zero_mult==N-length;unit_char=char//t**zero_mult;co,fs=unit_char.factor();reconstructed=fmpq_poly([co]);local_lengths=[];factor_records=[]
 for f,e in fs:
  reconstructed=reconstructed*f**e;sp=S.Poly.from_list([S.Rational(str(c))for c in reversed(f.coeffs())],nn);assert sp.is_irreducible;local_lengths.extend([int(e)]*int(f.degree()));factor_records.append({'residue_degree':int(f.degree()),'local_length':int(e),'polynomial_coefficients':list(map(str,f.coeffs()))})
 assert reconstructed==unit_char and sum(f.degree()for f,e in fs)==geom and sum(local_lengths)==length
 if value=='7':assert sorted(local_lengths)==[1,1,1,1,2,2,2,2]
 else:assert local_lengths==[1]*length
 r={'n':value,'actual_total_candidate_model_length':24,'all510_original_Q_and_Pf_operator_relations':True,'commuting_and_cyclic_literal_QQ_representation':True,'Punit_length':length,'Punit_geometric_points':geom,'geometric_local_lengths':sorted(local_lengths),'separating_element_factors':factor_records,'whole_model_geometric_points':total_geom,'AS_sufficiency_for_new_closed_values_asserted':False};records.append(r);print('PASS_LITERAL_ORIGINAL_CANDIDATE_LENGTH_AND_LOCAL_MULTIPLICITIES',value,length,geom,sorted(local_lengths),time.monotonic()-st,flush=True)
report={'status':'PASS_FIVE_CLOSED_DIAGONAL_ORIGINAL_CANDIDATE_SCHEMES_COUNTS_AND_LOCAL_LENGTHS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fibers':records,'full_closed_candidate_scheme_exhaustion_uses_pinned_finiteflat24_parent':True,'both_scalar_Nakayama_signs':True,'AS_sufficiency_for_new_closed_values_asserted':False,'new_closed_isomorphism_classification_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
