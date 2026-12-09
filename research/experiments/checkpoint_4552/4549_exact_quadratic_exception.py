from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
st=time.monotonic()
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
ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));D=json.load(open('work/4528_fresh_discriminant_sources.json'));Qraw=[fmpq_mpoly(s,ctx)for s in D['Q']];Fraw=[fmpq_mpoly(s,ctx)for s in D['Pf']];P=fmpq_mpoly(D['P'],ctx)
def convert(poly):
 dd={}
 for m,c in poly.to_dict().items():dd[m[1:]]=dd.get(m[1:],Z)+E(c)*q**int(m[0])
 return {m:c for m,c in dd.items()if c}
Q=list(map(convert,Qraw));F=list(map(convert,Fraw));dims=[1,9];mult={1:[{j:O}for j in range(9)]};records=[];literals=[]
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
 prime=1000000007
 while True:
  import sympy as S
  roots=nmod_poly([1,prime-6,1],prime).roots()
  if roots:
   root=int(roots[0][0])
   def ev(c):
    da,db=int(c.a.denominator)%prime,int(c.b.denominator)%prime
    if not da or not db:raise ZeroDivisionError
    return (int(c.a.numerator)%prime*pow(da,-1,prime)+root*int(c.b.numerator)%prime*pow(db,-1,prime))%prime
   try:sampled=[{j:ev(c)for j,c in row.items()}for row in rows];break
   except ZeroDivisionError:pass
  prime=int(S.nextprime(prime))
 M=nmod_mat([[row.get(j,0)for j in range(ncols)]for row in sampled],prime);RR,rank=M.rref();piv=[next(j for j in range(ncols)if RR[i,j])for i in range(rank)];free=[j for j in range(ncols)if j not in set(piv)];RT,rt=M.transpose().rref();assert rt==rank;basisrows=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];det=int(nmod_mat([[sampled[i].get(j,0)for j in piv]for i in basisrows],prime).det());assert det
 A=fmpq_mat(2*rank,2*rank);B=fmpq_mat(2*rank,len(free))
 for i,rk in enumerate(basisrows):
  for j,col in enumerate(piv):
   v=rows[rk].get(col,Z);A[2*i,2*j]=v.a;A[2*i,2*j+1]=-v.b;A[2*i+1,2*j]=v.b;A[2*i+1,2*j+1]=v.a+6*v.b
  for j,col in enumerate(free):v=rows[rk].get(col,Z);B[2*i,j]=-v.a;B[2*i+1,j]=-v.b
 print('EXACT_QUADRATIC_DIXON_READY',degree,2*rank,len(free),time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');assert A*X==B;co=[{}for j in range(ncols)]
 for k,j in enumerate(free):co[j]={k:O}
 for i,j in enumerate(piv):
  for k in range(len(free)):
   v=E(X[2*i,k],X[2*i+1,k])
   if v:co[j][k]=v
 for row in rows:
  acc={}
  for j,c in row.items():
   for k,v in co[j].items():acc[k]=acc.get(k,Z)+c*v
  assert not any(acc.values()),('ORIGINAL_QQ_QUADRATIC_ROW_FAILED',degree)
 for k,j in enumerate(free):assert co[j]=={k:O}
 mult[degree]=co;dims.append(len(free));rec={'degree':degree,'dimensions':len(free),'rank':rank,'prime':prime,'root':root,'positive_minor_rows':basisrows,'positive_minor_columns':piv,'minor_determinant':det};records.append(rec);literals.append({'degree':degree,'free_columns':free,'coordinates':[{str(k):v.encoded()for k,v in row.items()}for row in co]});import gzip;Path('work/4549_quadratic_exception_coordinates.json.gz').write_bytes(gzip.compress(json.dumps({'records':literals}).encode(),mtime=0));print('PASS_ACTUAL_QUADRATIC_FIELD_QUOTIENT',degree,len(free),time.monotonic()-st,flush=True)
qq,*w=ctx.gens();L=[w[0]-2*w[4],2*qq*(qq+1)*w[1]+(1-7*qq*qq)*w[3]-qq*qq*w[8],2*(qq+1)*w[2]+(-5*qq*qq-6*qq+5)*w[3]+qq*qq*w[8],(-qq*qq-4*qq+3)*w[3]+4*(qq+1)*w[5]+qq*qq*w[8],(qq*qq+4*qq-3)*w[3]+4*qq*(qq+1)*w[6]-qq*qq*w[8],w[7]-qq*w[4]];results=[]
for power in [1,2]:
 for j,l in enumerate(L):
  acc={}
  for ex,c in convert(P**power*l).items():
   for k,v in image(ex).items():acc[k]=acc.get(k,Z)+c*v
  zero=not any(acc.values());results.append({'P_power':power,'linear_index':j,'zero_in_actual_quadratic_field_quotient':zero});print('EXACT_QUADRATIC_TARGET',power,j,zero,time.monotonic()-st,flush=True)
report={'status':'EXACT_QUADRATIC_EXCEPTION_Q_SQUARED_MINUS6Q_PLUS1','minimal_polynomial':'q²−6q+1','dimensions':dims,'degree_records':records,'target_results':results,'seconds':time.monotonic()-st};Path('work/4549_exact_quadratic_exception.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',time.monotonic()-st,flush=True)
