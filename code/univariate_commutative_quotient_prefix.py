from pathlib import Path
import json,itertools,time,struct,io,math,subprocess,functools,gzip
from flint import nmod_mat
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
z=fmpq_poly([]);o=fmpq_poly([1]);q=fmpq_poly([0,1])
def ed(a,b):
 c,r=divmod(a,b);assert not r;return c
def lcm(a,b):return a*ed(b,a.gcd(b))
class Vec:
 def __init__(self,n,d=o):
  assert d
  h=d
  for a in n:
   h=h.gcd(a)
   if h.degree()==0:break
  n=[ed(a,h)for a in n];d=ed(d,h);lc=d.leading_coefficient();self.n=[a/lc for a in n];self.d=d/lc
 def iszero(self):return not any(self.n)
def vsum(ts,width):
 ts=[(a,v)for a,v in ts if a and not v.iszero()]
 if not ts:return Vec([z]*width)
 d=o
 for a,v in ts:d=lcm(d,v.d)
 ns=[z]*width
 for a,v in ts:
  mul=a*ed(d,v.d)
  for j,n in enumerate(v.n):
   if n:ns[j]=ns[j]+mul*n
 return Vec(ns,d)
def groups(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[1:],{})[int(m[0])]=c
 return {m:fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)])for m,cs in dd.items()}
def verify_quotient_prefix(source_data,coordinate_paths,selected,minor_metadata,last_degree=4):
 start=time.monotonic();src=source_data['context'];D={'Q':list(map(str,source_data['Q'])),'P':str(source_data['P']),'Pf':list(map(str,source_data['Pf']))}
 Q=[groups(p)for p in source_data['Q']];allF=[groups(p)for p in source_data['Pf']];F=[allF[j]for j in selected];mult={1:[Vec([o if j==i else z for j in range(9)])for i in range(9)]};dims=[1,9];basis={0:[(0,)*9],1:[tuple(int(i==j)for i in range(9))for j in range(9)]};records=[];positive_minors=[]
 @functools.cache
 def image(ex):
  degree=sum(ex)
  if degree==0:return Vec([o])
  letter=max(j for j,e in enumerate(ex)if e);pre=list(ex);pre[letter]-=1;v=image(tuple(pre));vout=vsum([(a,mult[degree][9*b+letter])for b,a in enumerate(v.n)if a],dims[degree]);return Vec(vout.n,vout.d*v.d)
 def generator_row(poly):
  terms=[];den=o
  for ex,c in poly.items():
   j=next(i for i,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;v=image(tuple(pre));terms.append((j,c,v));den=lcm(den,v.d)
  row={}
  for j,c,v in terms:
   mul=c*ed(den,v.d)
   for b,a in enumerate(v.n):
    if a:row[9*b+j]=row.get(9*b+j,z)+mul*a
  return {j:c for j,c in row.items()if c}
 for degree in range(2,last_degree+1):
  ncols=9*dims[-1];rows=[]
  for b in range(dims[degree-2]):
   for i,j in itertools.combinations(range(9),2):
    a=mult[degree-1][9*b+i];c=mult[degree-1][9*b+j];h=a.d.gcd(c.d);aa=ed(c.d,h);cc=ed(a.d,h);row={}
    for k,v in enumerate(a.n):
     if v:row[9*k+j]=row.get(9*k+j,z)+v*aa
    for k,v in enumerate(c.n):
     if v:row[9*k+i]=row.get(9*k+i,z)-v*cc
    if any(row.values()):rows.append({j:c for j,c in row.items()if c})
  for p in Q if degree==2 else F if degree==4 else []:
   row=generator_row(p)
   if row:rows.append(row)
  rec=json.loads(gzip.decompress(Path(coordinate_paths[degree-2]).read_bytes()));assert rec['degree']==degree and rec['ncols']==ncols;free=rec['free_columns'];width=len(free)
  def dec(cs):return fmpq_poly(list(map(fmpq,cs)))
  assert len(rec['coordinates'])==ncols
  co={j:Vec([dec(rec['coordinates'][j]['n'].get(str(k),[]))for k in range(width)],dec(rec['coordinates'][j]['d']))for j in range(ncols)}
  for k,j in enumerate(free):assert co[j].d==o and co[j].n==[o if a==k else z for a in range(width)]
  meta=minor_metadata[degree-2];assert len(meta['rows'])==len(meta['columns'])==ncols-width and len(set(meta['rows']))==len(meta['rows'])and len(set(meta['columns']))==len(meta['columns'])
  prime=meta.get('prime',1000000007);samples=[meta['sample']]if 'sample'in meta else[2,3,5,7,11,13];det=0
  for sample in samples:
   def ev(p):
    value=0
    for c in reversed(p.coeffs()):
     num,den=int(c.numerator)%prime,int(c.denominator)%prime;assert den;value=(value*sample+num*(1 if den==1 else pow(den,-1,prime)))%prime
    return value
   M=nmod_mat([[ev(rows[i][j])if j in rows[i]else 0 for j in meta['columns']]for i in meta['rows']],prime);det=int(M.det())
   if det:break
  assert det,'NO_POSITIVE_CONSTANT_RANK_MINOR'
  if 'determinant'in meta:assert det==meta['determinant']
  positive_minors.append(dict(meta,prime=prime,sample=sample,determinant=det));print('PASS_NONZERO_CONSTANT_MINOR_GIVES_QQ_Q_LOWER_RANK',degree,len(meta['rows']),det,time.monotonic()-start,flush=True)
  for row in rows:
   assert vsum([(p,co[j])for j,p in row.items()],width).iszero(),('ORIGINAL_RELATION_NOT_ZERO',degree)
  mult[degree]=[co[j]for j in range(ncols)];dims.append(width);basis[degree]=[]
  for col in free:
   b,j=divmod(col,9);ex=list(basis[degree-1][b]);ex[j]+=1;basis[degree].append(tuple(ex))
  for j,ex in enumerate(basis[degree]):
   v=image(ex);assert v.d==o and v.n==[o if k==j else z for k in range(width)]
  records.append({'degree':degree,'dimension':width,'rank':ncols-width,'source_rows':len(rows),'seconds':time.monotonic()-start});print('PASS_INDEPENDENT_COMPLETE_COMMUTATIVE_QUOTIENT',degree,width,time.monotonic()-start,flush=True)
 for j,pf in enumerate(allF):assert vsum([(p,image(ex))for ex,p in pf.items()],dims[4]).iszero(),('ORIGINAL_PF_NOT_ZERO',j)
 print('PASS_ALL495_ORIGINAL_PF',time.monotonic()-start,flush=True)
 return {'status':'PASS_INDEPENDENT_ORIGINAL_TRUNCATED_COMMUTATIVE_QUOTIENT','dimensions':dims,'degrees':records,'positive_constant_minors':positive_minors,'seconds':time.monotonic()-start}
