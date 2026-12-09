from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
class E:
 __slots__=('a','b')
 def __init__(self,a=0,b=0):self.a=fmpq(a);self.b=fmpq(b)
 def __bool__(self):return bool(self.a or self.b)
 def __eq__(self,v):v=K(v);return self.a==v.a and self.b==v.b
 def __neg__(self):return E(-self.a,-self.b)
 def __add__(self,v):v=K(v);return E(self.a+v.a,self.b+v.b)
 __radd__=__add__
 def __sub__(self,v):return self+-K(v)
 def __rsub__(self,v):return K(v)+-self
 def __mul__(self,v):
  v=K(v);bd=self.b*v.b;return E(self.a*v.a-bd,self.a*v.b+self.b*v.a+6*bd)
 __rmul__=__mul__
 def __truediv__(self,v):
  v=K(v);norm=v.a*v.a+6*v.a*v.b+v.b*v.b;assert norm;return self*E((v.a+6*v.b)/norm,-v.b/norm)
 def __pow__(self,n):
  out=O;base=self
  while n:
   if n&1:out=out*base
   n//=2
   if n:base=base*base
  return out
 def encoded(self):return [str(self.a),str(self.b)]
def K(v):return v if isinstance(v,E)else E(v)
Z=E();O=E(1);q=E(0,1);assert q*q-6*q+1==Z
def verify_quadratic_exception(source_data,literal,metadata):
 st=time.monotonic()
 def convert(poly):
  dd={}
  for m,c in poly.to_dict().items():dd[m[1:]]=dd.get(m[1:],Z)+E(c)*q**int(m[0])
  return {m:c for m,c in dd.items()if c}
 Q=list(map(convert,source_data['Q']));F=list(map(convert,source_data['Pf']));dims=[1,9];mult={1:[{j:O}for j in range(9)]};records=[]
 @functools.cache
 def image(ex):
  degree=sum(ex)
  if not degree:return {0:O}
  j=max(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1;out={}
  for b,c in image(tuple(pre)).items():
   for k,v in mult[degree][9*b+j].items():out[k]=out.get(k,Z)+c*v
  return {j:c for j,c in out.items()if c}
 for degree in range(2,8):
  ncols=9*dims[-1];rows=[]
  for b in range(dims[degree-2]):
   for i,j in itertools.combinations(range(9),2):
    row={}
    for k,c in mult[degree-1][9*b+i].items():row[9*k+j]=row.get(9*k+j,Z)+c
    for k,c in mult[degree-1][9*b+j].items():row[9*k+i]=row.get(9*k+i,Z)-c
    row={j:c for j,c in row.items()if c}
    if row:rows.append(row)
  for poly in Q if degree==2 else F if degree==4 else []:
   row={}
   for ex,c in poly.items():
    j=next(j for j,e in enumerate(ex)if e);pre=list(ex);pre[j]-=1
    for k,v in image(tuple(pre)).items():row[9*k+j]=row.get(9*k+j,Z)+c*v
   row={j:c for j,c in row.items()if c}
   if row:rows.append(row)
  rec=literal['records'][degree-2];meta=metadata['degree_records'][degree-2];assert rec['degree']==degree and meta['degree']==degree;free=rec['free_columns'];rank=ncols-len(free);assert rank==meta['rank'];co=[{int(k):E(*value)for k,value in row.items()}for row in rec['coordinates']];assert len(co)==ncols
  prime=meta['prime'];root=meta['root'];assert (root*root-6*root+1)%prime==0
  def ev(c):
   da,db=int(c.a.denominator)%prime,int(c.b.denominator)%prime;assert da and db;return (int(c.a.numerator)%prime*pow(da,-1,prime)+root*int(c.b.numerator)%prime*pow(db,-1,prime))%prime
  selected_rows=meta['positive_minor_rows'];selected_cols=meta['positive_minor_columns'];assert len(selected_rows)==len(selected_cols)==rank
  minor=nmod_mat([[ev(rows[i].get(j,Z))for j in selected_cols]for i in selected_rows],prime);det=int(minor.det());assert det==meta['minor_determinant']and det
  for row in rows:
   acc={}
   for j,c in row.items():
    for k,v in co[j].items():acc[k]=acc.get(k,Z)+c*v
   assert not any(acc.values()),('ORIGINAL_QQ_QUADRATIC_ROW_FAILED',degree)
  for k,j in enumerate(free):assert co[j]=={k:O}
  mult[degree]=co;dims.append(len(free));records.append({'degree':degree,'rank':rank,'dimension':len(free),'positive_GF_minor':det,'all_original_quadratic_field_rows_zero':True});print('PASS_LITERAL_ACTUAL_QUADRATIC_FIELD_QUOTIENT',degree,len(free),time.monotonic()-st,flush=True)
 ctx=source_data['context'];P=source_data['P'];qq,*w=ctx.gens();L=[w[0]-2*w[4],2*qq*(qq+1)*w[1]+(1-7*qq*qq)*w[3]-qq*qq*w[8],2*(qq+1)*w[2]+(-5*qq*qq-6*qq+5)*w[3]+qq*qq*w[8],(-qq*qq-4*qq+3)*w[3]+4*(qq+1)*w[5]+qq*qq*w[8],(qq*qq+4*qq-3)*w[3]+4*qq*(qq+1)*w[6]-qq*qq*w[8],w[7]-qq*w[4]];results=[]
 for power in [1,2]:
  for j,l in enumerate(L):
   acc={}
   for ex,c in convert(P**power*l).items():
    for k,v in image(ex).items():acc[k]=acc.get(k,Z)+c*v
   zero=not any(acc.values());results.append({'P_power':power,'linear_index':j,'zero_in_actual_quadratic_field_quotient':zero});print('EXACT_QUADRATIC_TARGET',power,j,zero,time.monotonic()-st,flush=True)
 assert dims==[1,9,30,48,29,30,32,35]and all(r['zero_in_actual_quadratic_field_quotient']==(r['P_power']==2)for r in results)
 return {'status':'PASS_EXACT_QUADRATIC_EXCEPTION_SIX_LINEAR_NECESSITIES','dimensions':dims,'degree_records':records,'target_results':results,'seconds':time.monotonic()-st}
