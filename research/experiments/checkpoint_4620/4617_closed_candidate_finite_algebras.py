from pathlib import Path
import sys,json,itertools,functools,time,gzip
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());ctx=source['context'];zero=fmpq(0);N=24;prime=1000000007
monoms=[]
for word in itertools.combinations_with_replacement(range(9),4):monoms.append(tuple(word.count(j)for j in range(9)))
monoms.sort(key=lambda ex:(ex[8]>0,ex));assert len(monoms)==495 and sum(ex[8]==0 for ex in monoms)==330;where={ex:i for i,ex in enumerate(monoms)};pairs=list(itertools.combinations_with_replacement(range(9),2));records=[]
def specialize(poly,at):
 d={}
 for ex,c in poly.to_dict().items():d[ex[1:]]=d.get(ex[1:],zero)+c*at**int(ex[0])
 return {ex:c for ex,c in d.items()if c}
def gf(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
def ident():
 A=fmpq_mat(N,N)
 for j in range(N):A[j,j]=1
 return A
for value in ['0','2','5/3','7','-2']:
 at=fmpq(value);Q=[specialize(p,at)for p in source['Q']];F=[specialize(p,at)for p in source['Pf']];P=specialize(source['P'],at);rows=[]
 for q in Q:
  for i,j in pairs:
   col={}
   for ex,c in q.items():
    ee=list(ex);ee[i]+=1;ee[j]+=1;col[tuple(ee)]=c
   rows.append(col)
 rows+=F;assert len(rows)==1170;M=nmod_mat([[gf(row.get(ex,zero))for ex in monoms]for row in rows],prime);R,rank=M.rref();assert rank==471,('BAD_GF_RANK_OR_NOT_GENERIC_STRATUM',value,rank);piv=[next(j for j in range(495)if R[i,j])for i in range(rank)];assert piv[:330]==list(range(330)),('THIS_CLOSED_CHART_NOT_CERTIFIED',value);free=[j for j in range(495)if j not in set(piv)];assert len(free)==N and all(monoms[j][8]for j in free);RT,rt=M.transpose().rref();assert rt==rank;selected=[next(j for j in range(1170)if RT[i,j])for i in range(rank)];det=int(nmod_mat([[M[i,j]for j in piv]for i in selected],prime).det());assert det
 A=fmpq_mat([[rows[i].get(monoms[j],zero)for j in piv]for i in selected]);B=fmpq_mat([[-rows[i].get(monoms[j],zero)for j in free]for i in selected]);print('CLOSED_QQ_AFFINE_SQUARE_READY',value,471,N,time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');co=[None]*495
 for k,j in enumerate(free):co[j]=[fmpq(int(a==k))for a in range(N)]
 for i,j in enumerate(piv):co[j]=[X[i,k]for k in range(N)]
 MM=fmpq_mat([[row.get(ex,zero)for ex in monoms]for row in rows]);CM=fmpq_mat(co);assert MM*CM==fmpq_mat(1170,N),('QQ_SOURCE_ROW_NONZERO',value);basis=[monoms[j][:8]for j in free];I=ident();Z=fmpq_mat(N,N)
 def coordinate(ex8):
  assert sum(ex8)<=4;return co[where[tuple(ex8)+(4-sum(ex8),)]]
 unit=fmpq_mat([[c]for c in coordinate((0,)*8)]);mult=[]
 for j in range(8):
  columns=[]
  for ex in basis:
   ee=list(ex);ee[j]+=1;columns.append(coordinate(tuple(ee)))
  mult.append(fmpq_mat([[columns[k][a]for k in range(N)]for a in range(N)]))
 assert all(mult[i]*mult[j]==mult[j]*mult[i]for i,j in itertools.combinations(range(8),2))
 @functools.cache
 def monomial(ex):
  if not any(ex):return I
  j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;return mult[j]*monomial(tuple(pre))
 def evaluate(poly):
  T=fmpq_mat(N,N)
  for ex,c in poly.items():T=T+c*monomial(ex[:8])
  return T
 assert all(evaluate(q)==Z for q in Q);assert all(evaluate(f)==Z for f in F)
 basisM=[monomial(ex)for ex in basis]
 for k,BM in enumerate(basisM):assert BM*unit==fmpq_mat([[int(a==k)]for a in range(N)])
 PM=evaluate(P);cp=PM.charpoly();valuation=next(j for j,c in enumerate(cp.coeffs())if c);t=fmpq_poly([0,1]);T=t**valuation;G=cp//T;g,u,v=T.xgcd(G);assert g==fmpq_poly([1])and u*T+v*G==g
 def evaluate_P(poly):
  B=fmpq_mat(N,N)
  for c in reversed(poly.coeffs()):B=B*PM+c*I
  return B
 E=evaluate_P(u*T);assert E*E==E and E*PM==PM*E;_,plen=E.rref();assert sum(E[j,j]for j in range(N))==plen;assert plen<=12
 def trace_gram(projector):
  projected=[projector*B for B in basisM]
  left=fmpq_mat([[B[i,j]for i in range(N)for j in range(N)]for B in projected]);right=fmpq_mat([[B[j,i]for B in basisM]for i in range(N)for j in range(N)]);return left*right
 Gram=trace_gram(E);_,geom=Gram.rref();allGram=trace_gram(I);_,totalgeom=allGram.rref();assert geom<=plen<=12
 folder=Path('work/4617_closed_n'+value.replace('/','_'));folder.mkdir(exist_ok=True);literal={'n':value,'basis_monomials':basis,'unit_vector':[str(unit[i,0])for i in range(N)],'multiplication_matrices':[[[str(M[i,j])for j in range(N)]for i in range(N)]for M in mult],'Punit_idempotent':[[str(E[i,j])for j in range(N)]for i in range(N)],'P_characteristic_polynomial':list(map(str,cp.coeffs())),'QQ_relation_all_rows_verified':True,'positive_minor':{'prime':prime,'rows':selected,'columns':piv,'determinant':det}};(folder/'finite_algebra_literal.json.gz').write_bytes(gzip.compress(json.dumps(literal).encode(),mtime=0));r={'n':value,'status':'EXACT_QQ_FINITE_CANDIDATE_ALGEBRA_PUNIT_LENGTH_AND_TRACE_RANK','total_model_length':24,'total_geometric_points_by_trace':totalgeom,'Punit_length':plen,'Punit_geometric_points_by_trace':geom,'P_zero_generalized_eigenspace_length':24-plen,'P_charpoly_zero_multiplicity':valuation,'all_Q15_and_Pf495_matrix_relations_zero':True,'basis_cyclic_and_commuting_multiplication_matrices':True,'AS_sufficiency_asserted':False,'seconds':time.monotonic()-st};records.append(r);Path('work/4617_closed_candidate_finite_algebras.json').write_text(json.dumps(records,indent=2)+'\n');print('EXACT_CLOSED_CANDIDATE_COUNTS',r,flush=True)
