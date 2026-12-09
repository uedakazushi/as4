from pathlib import Path
import json,gzip,itertools,functools,time,sys
from flint import fmpq,fmpq_mat,nmod_mat
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
st=time.monotonic();data=fresh_diagonal_sources(Path.cwd());p=1000000007;NV=9;allreports=[]
def specialize(poly,at):
 d={}
 for ex,c in poly.to_dict().items():d[ex[1:]]=d.get(ex[1:],fmpq(0))+c*at**int(ex[0])
 return {ex:c for ex,c in d.items()if c}
def gf(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
for value,expected in [(1,[1,9,32,65,40]),(-1,[1,9,32,65,58]),(3,[1,9,30,50,45])]:
 at=fmpq(value);Q=[specialize(poly,at)for poly in data['Q']];F=[specialize(poly,at)for poly in data['Pf']];dims=[1,NV];mult={1:[{j:fmpq(1)}for j in range(NV)]};basis={0:[(0,)*NV],1:[tuple(int(i==j)for i in range(NV))for j in range(NV)]};records=[];out=Path('work/4593_fixed_n'+str(value));out.mkdir(exist_ok=True)
 @functools.cache
 def image(ex):
  degree=sum(ex)
  if not degree:return {0:fmpq(1)}
  j=max(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;z={}
  for b,c in image(tuple(pre)).items():
   for k,v in mult[degree][NV*b+j].items():z[k]=z.get(k,fmpq(0))+c*v
  return {k:v for k,v in z.items()if v}
 for degree in [2,3,4]:
  ncols=NV*dims[-1];rows=[];labels=[]
  for b in range(dims[degree-2]):
   for i,j in itertools.combinations(range(NV),2):
    row={}
    for k,c in mult[degree-1][NV*b+i].items():row[NV*k+j]=row.get(NV*k+j,fmpq(0))+c
    for k,c in mult[degree-1][NV*b+j].items():row[NV*k+i]=row.get(NV*k+i,fmpq(0))-c
    row={j:c for j,c in row.items()if c}
    if row:rows.append(row);labels.append(['comm',b,i,j])
  for gi,poly in enumerate(Q if degree==2 else F if degree==4 else []):
   row={}
   for ex,c in poly.items():
    j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1
    for k,v in image(tuple(pre)).items():row[NV*k+j]=row.get(NV*k+j,fmpq(0))+c*v
   row={j:c for j,c in row.items()if c}
   if row:rows.append(row);labels.append(['generator',degree,gi])
  M=nmod_mat([[gf(row.get(j,fmpq(0)))for j in range(ncols)]for row in rows],p);RR,rank=M.rref();piv=[next(j for j in range(ncols)if RR[i,j])for i in range(rank)];free=[j for j in range(ncols)if j not in set(piv)];RT,rt=M.transpose().rref();assert rt==rank;ids=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];det=int(nmod_mat([[M[i,j]for j in piv]for i in ids],p).det());assert det
  A=fmpq_mat([[rows[i].get(j,fmpq(0))for j in piv]for i in ids]);B=fmpq_mat([[-rows[i].get(j,fmpq(0))for j in free]for i in ids]);print('EXACT_FIXED_QQ_SQUARE_READY',value,degree,rank,len(free),time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');co=[{}for j in range(ncols)]
  for k,j in enumerate(free):co[j]={k:fmpq(1)}
  for i,j in enumerate(piv):co[j]={k:X[i,k]for k in range(len(free))if X[i,k]}
  MM=fmpq_mat([[row.get(j,fmpq(0))for j in range(ncols)]for row in rows]);CM=fmpq_mat([[co[j].get(k,fmpq(0))for k in range(len(free))]for j in range(ncols)]);assert MM*CM==fmpq_mat(len(rows),len(free)),('ACTUAL_QQ_RELATION_NOT_ZERO',value,degree)
  mult[degree]=co;dims.append(len(free));basis[degree]=[]
  for col in free:
   b,j=divmod(col,NV);ex=list(basis[degree-1][b]);ex[j]+=1;basis[degree].append(tuple(ex))
  for k,ex in enumerate(basis[degree]):assert image(ex)=={k:fmpq(1)}
  literal={'degree':degree,'n':str(value),'free_columns':free,'coordinates':[{str(k):str(c)for k,c in col.items()}for col in co]};(out/('d'+str(degree)+'_coordinates.json.gz')).write_bytes(gzip.compress(json.dumps(literal).encode(),mtime=0));records.append({'degree':degree,'dimension':len(free),'source_rows':len(rows),'rank':rank,'minor_rows':ids,'minor_columns':piv,'minor_determinant':det,'formal_minor_row_labels':[labels[i]for i in ids]});print('PASS_ACTUAL_FIXED_QQ_QUOTIENT',value,degree,len(free),time.monotonic()-st,flush=True)
 for poly in F:
  z={}
  for ex,c in poly.items():
   for j,v in image(ex).items():z[j]=z.get(j,fmpq(0))+c*v
  assert not any(z.values())
 assert dims==expected;report={'n':value,'dimensions':dims,'degree_certificates':records,'all_actual_source_rows_zero':True,'free_monomial_columns_identity':True,'all495_original_Pf_zero':True,'status':'PASS_LITERAL_ACTUAL_QQ_FIXED_DIAGONAL_COMMUTATIVE_QUOTIENT','seconds':time.monotonic()-st};allreports.append(report);Path('work/4593_exact_fixed_diagonal_quotients.json').write_text(json.dumps(allreports,indent=2)+'\n');print(report['status'],value,dims,time.monotonic()-st,flush=True)
