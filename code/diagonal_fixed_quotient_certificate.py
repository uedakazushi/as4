"""Literal QQ quotient maps and positive minors at the three exceptional diagonal values."""
from pathlib import Path
import functools,gzip,itertools,json,time
from flint import fmpq,fmpq_mat,nmod_mat

def verify_fixed_quotients(source,coordinate_directories,rank_records):
 st=time.monotonic();NV=9;prime=1000000007;reports=[];rank_records={int(r['n']):r for r in rank_records}
 def specialize(poly,at):
  d={}
  for ex,c in poly.to_dict().items():d[ex[1:]]=d.get(ex[1:],fmpq(0))+c*at**int(ex[0])
  return {ex:c for ex,c in d.items()if c}
 def gf(c):
  assert int(c.denominator)%prime
  return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 for value,expected in [(1,[1,9,32,65,40]),(-1,[1,9,32,65,58]),(3,[1,9,30,50,45])]:
  Q=[specialize(p,fmpq(value))for p in source['Q']];F=[specialize(p,fmpq(value))for p in source['Pf']];dims=[1,NV];mult={1:[{j:fmpq(1)}for j in range(NV)]};basis={0:[(0,)*NV],1:[tuple(int(i==j)for i in range(NV))for j in range(NV)]};records=[]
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
   path=Path(coordinate_directories[str(value)])/('d'+str(degree)+'_coordinates.json.gz');literal=json.loads(gzip.decompress(path.read_bytes()));assert literal['degree']==degree and literal['n']==str(value);free=literal['free_columns'];co=[{int(k):fmpq(c)for k,c in col.items()}for col in literal['coordinates']];assert len(co)==ncols
   for k,j in enumerate(free):assert co[j]=={k:fmpq(1)}
   meta=rank_records[value]['degree_certificates'][degree-2];assert meta['degree']==degree and meta['source_rows']==len(rows);rids=meta['minor_rows'];piv=meta['minor_columns'];assert len(rids)==len(piv)==ncols-len(free)==meta['rank'];assert [labels[i]for i in rids]==meta['formal_minor_row_labels'];M=nmod_mat([[gf(rows[i].get(j,fmpq(0)))for j in piv]for i in rids],prime);det=int(M.det());assert det==meta['minor_determinant'] and det
   MM=fmpq_mat([[row.get(j,fmpq(0))for j in range(ncols)]for row in rows]);CM=fmpq_mat([[co[j].get(k,fmpq(0))for k in range(len(free))]for j in range(ncols)]);assert MM*CM==fmpq_mat(len(rows),len(free)),('ACTUAL_QQ_RELATION_NOT_ZERO',value,degree)
   mult[degree]=co;dims.append(len(free));basis[degree]=[]
   for col in free:
    b,j=divmod(col,NV);ex=list(basis[degree-1][b]);ex[j]+=1;basis[degree].append(tuple(ex))
   for k,ex in enumerate(basis[degree]):assert image(ex)=={k:fmpq(1)}
   records.append({'degree':degree,'dimension':len(free),'rank':len(piv),'positive_GF_minor':det,'all_actual_QQ_source_rows_zero':True});print('LITERAL_FIXED_QQ_QUOTIENT_VERIFIED',value,degree,len(free),time.monotonic()-st,flush=True)
  for poly in F:
   z={}
   for ex,c in poly.items():
    for j,v in image(ex).items():z[j]=z.get(j,fmpq(0))+c*v
   assert not any(z.values())
  assert dims==expected;reports.append({'n':value,'dimensions':dims,'degrees':records,'all495_original_Pf_zero':True})
 return {'status':'PASS_INDEPENDENT_LITERAL_QQ_THREE_FIXED_DIAGONAL_QUOTIENTS','fibers':reports,'seconds':time.monotonic()-st}
