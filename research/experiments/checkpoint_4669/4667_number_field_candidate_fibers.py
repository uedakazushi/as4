"""Exact original candidate fibers over a quadratic coefficient field, via QQ block solves."""
from pathlib import Path
import sys,json,gzip,itertools,functools,time,sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());ctx=source['context'];ng,*W=ctx.gens();T=fmpq_poly([0,1]);N=24;monoms=[]
for word in itertools.combinations_with_replacement(range(9),4):monoms.append(tuple(word.count(j) for j in range(9)))
monoms.sort(key=lambda ex:(ex[8]>0,ex));where={ex:j for j,ex in enumerate(monoms)};pairs=list(itertools.combinations_with_replacement(range(9),2));reports=[]
for label,coefficients in [('fzero_quadratic',['-7','-2','1']),('imaginary',['1','0','1']),('auxiliary_quadratic',['1/2','-1/2','1'])]:
 mod=fmpq_poly([fmpq(c) for c in coefficients]);d=int(mod.degree());assert d==2 and S.Poly(sum(S.Rational(c)*S.Symbol('n')**j for j,c in enumerate(coefficients)),S.Symbol('n')).is_irreducible
 z=fmpq_poly([]);one=fmpq_poly([1]);tp=[one,T]
 @functools.cache
 def regular(key):
  a=fmpq_poly(list(key));cols=[(a*t)%mod for t in tp];return tuple(tuple(col[i] for col in cols) for i in range(d))
 def reg(a):return regular(tuple(a.coeffs()))
 def vec(a):return [a[j] for j in range(d)]
 for chart in [0,1]:
  sub=[ng]+W[:8]+[W[8]-chart*W[0]]
  def spec(poly):
   dd={}
   for ex,c in poly.compose(*sub).to_dict().items():dd[ex[1:]]=dd.get(ex[1:],z)+c*T**ex[0]
   return {ex:v%mod for ex,v in dd.items() if v%mod}
  Q=[spec(p) for p in source['Q']];Pf=[spec(p) for p in source['Pf']];P=spec(source['P']);rows=[]
  for q in Q:
   for a,b in pairs:
    row={}
    for ex,c in q.items():ee=list(ex);ee[a]+=1;ee[b]+=1;row[tuple(ee)]=c
    rows.append(row)
  rows+=Pf;assert len(rows)==1170
  symbol=S.Symbol('n');found=False
  for prime in S.primerange(1000000000,1000010000):
   prime=int(prime)
   if prime%4!=1:continue
   roots=S.Poly(sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*symbol**j for j,c in enumerate(mod.coeffs())),symbol,modulus=prime).ground_roots()
   if roots:at=int(next(iter(roots)))%prime;found=True;break
  assert found
  def sample(a):return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,j,prime) for j,c in enumerate(a.coeffs()))%prime
  GM=nmod_mat([[sample(row.get(ex,z)) for ex in monoms] for row in rows],prime);ER,rank=GM.rref();assert rank==471,(label,chart,rank);piv=[next(j for j in range(495) if ER[i,j]) for i in range(rank)]
  if piv[:330]!=list(range(330)):
   print('NUMBER_FIELD_CHART_NOT_CERTIFIED',label,chart,flush=True);continue
  break
 else:
  reports.append({'label':label,'status':'NO_TESTED_AFFINE_CHART_CERTIFIED'});Path('work/4667_number_field_candidate_fibers.json').write_text(json.dumps(reports,indent=2)+'\n');continue
 free=[j for j in range(495) if j not in set(piv)];assert len(free)==N;ET,rk=GM.transpose().rref();assert rk==rank;selected=[next(j for j in range(1170) if ET[i,j]) for i in range(rank)];det=int(nmod_mat([[GM[i,j] for j in piv] for i in selected],prime).det());assert det;pivwhere={monoms[j]:k for k,j in enumerate(piv)};freewhere={monoms[j]:k for k,j in enumerate(free)}
 A=fmpq_mat(d*rank,d*rank);B=fmpq_mat(d*rank,N)
 for ri,i in enumerate(selected):
  for ex,c in rows[i].items():
   if ex in pivwhere:
    j=pivwhere[ex];rr=reg(c)
    for a in range(d):
     for b in range(d):A[d*ri+a,d*j+b]=rr[a][b]
   elif ex in freewhere:
    j=freewhere[ex]
    for a in range(d):B[d*ri+a,j]=-c[a]
 print('NUMBER_FIELD_QQ_BLOCK_SQUARE_READY',label,chart,A.nrows(),time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');assert A*X==B
 coordinates=[None]*495
 for k,j in enumerate(free):coordinates[j]=[one if a==k else z for a in range(N)]
 for k,j in enumerate(piv):coordinates[j]=[fmpq_poly([X[d*k+a,c] for a in range(d)]) for c in range(N)]
 CM=fmpq_mat([[coordinates[j][c][a] for c in range(N)] for j in range(495) for a in range(d)]);MM=fmpq_mat(d*1170,d*495)
 for i,row in enumerate(rows):
  for ex,c in row.items():
   j=where[ex];rr=reg(c)
   for a in range(d):
    for b in range(d):MM[d*i+a,d*j+b]=rr[a][b]
 assert MM*CM==fmpq_mat(d*1170,N);print('NUMBER_FIELD_ALL1170_ORIGINAL_ROWS_PASS',label,time.monotonic()-st,flush=True)
 basis=[monoms[j][:8] for j in free]
 def coordinate(ex):return coordinates[where[tuple(ex)+(4-sum(ex),)]]
 def flat(v):return [c[a] for c in v for a in range(d)]
 unit=fmpq_mat([[c] for c in flat(coordinate((0,)*8))]);I=fmpq_mat(d*N,d*N)
 for j in range(d*N):I[j,j]=1
 ZZ=fmpq_mat(d*N,d*N)
 @functools.cache
 def scalar(key):
  rr=regular(key);out=fmpq_mat(d*N,d*N)
  for j in range(N):
   for a in range(d):
    for b in range(d):out[d*j+a,d*j+b]=rr[a][b]
  return out
 NS=scalar(tuple(T.coeffs()));M=[]
 for k in range(8):
  mat=fmpq_mat(d*N,d*N)
  for j,ex in enumerate(basis):
   ee=list(ex);ee[k]+=1;v=coordinate(tuple(ee))
   for i,c in enumerate(v):
    rr=reg(c)
    for a in range(d):
     for b in range(d):mat[d*i+a,d*j+b]=rr[a][b]
  M.append(mat)
 assert all(M[i]*M[j]==M[j]*M[i] for i,j in itertools.combinations(range(8),2));assert all(NS*m==m*NS for m in M)
 @functools.cache
 def monomial_vector(ex):
  if not any(ex):return unit
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return M[j]*monomial_vector(tuple(pre))
 for ex in monoms:
  ex8=ex[:8];assert monomial_vector(ex8)==fmpq_mat([[c] for c in flat(coordinate(ex8))])
 @functools.cache
 def monomial_matrix(ex):
  if not any(ex):return I
  j=next(j for j,e in enumerate(ex) if e);pre=list(ex);pre[j]-=1;return M[j]*monomial_matrix(tuple(pre))
 basisM=[monomial_matrix(ex) for ex in basis]
 for j,BM in enumerate(basisM):
  assert BM*unit==fmpq_mat([[int(k==d*j)] for k in range(d*N)])
  assert NS*BM*unit==fmpq_mat([[int(k==d*j+1)] for k in range(d*N)])
 # All 510 original relations as exact homogeneous source coordinates.
 AR=fmpq_mat(d*510,d*495)
 for i,p in enumerate(Q+Pf):
  degree=2 if i<15 else 4
  for ex,c in p.items():
   ee=list(ex);ee[8]+=4-degree;j=where[tuple(ee)];rr=reg(c)
   for a in range(d):
    for b in range(d):AR[d*i+a,d*j+b]=rr[a][b]
 assert AR*CM==fmpq_mat(d*510,N)
 pvec=[z]*N
 for ex,c in P.items():
  for j,v in enumerate(coordinate(ex[:8])):pvec[j]=(pvec[j]+c*v)%mod
 PM=fmpq_mat(d*N,d*N)
 for c,BM in zip(pvec,basisM):
  if c:PM=PM+scalar(tuple(c.coeffs()))*BM
 assert PM*unit==fmpq_mat([[c] for c in flat(pvec)]);cp=PM.charpoly();valuation=next(j for j,c in enumerate(cp.coeffs()) if c);L0=T**valuation;G=cp//L0;g,u,v=L0.xgcd(G);assert g==one
 E=fmpq_mat(d*N,d*N)
 for c in reversed((u*L0).coeffs()):E=E*PM+c*I
 assert E*E==E;plen=int(E.rank());QB=[a for BM in basisM for a in [BM,NS*BM]];projected=[E*BM for BM in QB];left=fmpq_mat([[BM[i,j] for i in range(d*N) for j in range(d*N)] for BM in projected]);right=fmpq_mat([[BM[j,i] for BM in QB] for i in range(d*N) for j in range(d*N)]);gram=left*right;geom=int(gram.rank());assert plen%d==geom%d==0 and geom<=plen<=12*d
 folder=Path('work/4667_'+label+'_chart'+str(chart));folder.mkdir(exist_ok=True);literal={'coefficient_minimal_polynomial':coefficients,'chart':chart,'basis_monomials':basis,'unit_vector':list(map(str,unit.entries())),'n_scalar_matrix':[[str(c) for c in row] for row in NS.tolist()],'multiplication_matrices':[[[str(c) for c in row] for row in mat.tolist()] for mat in M],'Punit_idempotent':[[str(c) for c in row] for row in E.tolist()],'P_characteristic_polynomial':list(map(str,cp.coeffs())),'positive_minor':{'prime':prime,'n_mod':at,'rows':selected,'columns':piv,'determinant':det}}
 (folder/'finite_algebra_literal.json.gz').write_bytes(gzip.compress(json.dumps(literal).encode(),mtime=0));r={'label':label,'status':'EXACT_QUADRATIC_COEFFICIENT_FIELD_FULL_ORIGINAL_FINITE_CANDIDATE_ALGEBRA','minimal_polynomial':coefficients,'chart':chart,'per_closed_coefficient_model_length':24,'per_closed_coefficient_Punit_length':plen//d,'per_closed_coefficient_Punit_geometric_points':geom//d,'QQ_regular_representation_dimension':d*N,'all1170_original_source_rows_zero':True,'all510_original_conditions_zero':True,'all495_monomial_multiplication_vectors_consistent':True,'commuting_M8_and_n_scalar':True,'QQ_unit_cyclic_full48_basis':True,'AS_sufficiency_asserted':False,'seconds':time.monotonic()-st};reports.append(r);Path('work/4667_number_field_candidate_fibers.json').write_text(json.dumps(reports,indent=2)+'\n');print('NUMBER_FIELD_CANDIDATE_COUNTS',r,flush=True)
