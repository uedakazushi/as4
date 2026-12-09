"""Fraction-free exact full first-form kernel on the binary-zero free chart."""
from pathlib import Path
import json,gzip,time,sys,hashlib,sympy as s
from flint import fmpq,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();dep=Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json');data=json.loads(dep.read_text());source=next(r for r in data['charts']if r['chart']=='v_one');base=next(r for r in data['charts']if r['chart']=='v_zero');free=base['compact_free_rows'];x,y,u,w=s.symbols('x y u w',real=True);ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');zero=ctx.constant(0);one=ctx.constant(1);terms=[];pole=0
for i,row in enumerate(source['polynomial_kernel']):
 delta=int(5 in PAIRS[i]);rr=[]
 for text in row:
  entries=[]
  for (a,b,c,d),co in s.Poly(s.sympify(text,locals={'x':x,'y':y,'u':u,'w':w}),x,y,u,w,domain=s.QQ).terms():
   if not co:continue
   neg=a+b+c+d+delta;pole=max(pole,neg);entries.append((a,b,neg,fmpq(str(co))))
  rr.append(entries)
 terms.append(rr)
N=[]
for row in terms:
 rr=[]
 for entries in row:
  dd={}
  for a,b,neg,c in entries:dd[a,b,pole-neg]=dd.get((a,b,pole-neg),fmpq(0))+c
  rr.append(ctx.from_dict(dd))
 N.append(rr)
M=[list(N[i])for i in free];A=[row+[one if i==j else zero for j in range(12)]for i,row in enumerate(M)];prev=one
def exact(a,b):q,r=divmod(a,b);assert not r;return q
for k in range(11):
 pivot=next(i for i in range(k,12)if A[i][k]);A[k],A[pivot]=A[pivot],A[k];pk=A[k][k]
 for i in range(k+1,12):
  factor=A[i][k]
  for j in range(k+1,24):A[i][j]=exact(pk*A[i][j]-factor*A[k][j],prev)
  A[i][k]=zero
 prev=pk
 if k%2==0:print('BAREISS_GLOBAL_KERNEL',k,'pivotterms',len(pk.to_dict()),time.monotonic()-st,flush=True)
D=A[11][11];assert D;Y=[[zero for j in range(12)]for i in range(12)]
for i in range(11,-1,-1):
 for j in range(12):Y[i][j]=exact(D*A[i][12+j]-sum((A[i][k]*Y[k][j]for k in range(i+1,12)),zero),A[i][i])
assert all(sum((M[i][k]*Y[k][j]for k in range(12)),zero)==(D if i==j else zero)for i in range(12)for j in range(12));print('PASS_GLOBAL12_INVERSE_IDENTITY','Dterms',len(D.to_dict()),'degree',D.total_degree(),time.monotonic()-st,flush=True)
K=[[sum((row[k]*Y[k][j]for k in range(12)),zero)for j in range(12)]for row in N];content=D
for row in K:
 for q in row:
  if q:content=content.gcd(q)
D=exact(D,content);K=[[exact(q,content)for q in row]for row in K];assert all(K[free[i]][j]==(D if i==j else zero)for i in range(12)for j in range(12));constant=D.to_dict().get((0,0,0),fmpq(0));assert constant;D/=constant;K=[[q/constant for q in row]for row in K]
# At t=0 the canonical basis is precisely the previous all-(x,y) basis.
for i,row in enumerate(K):
 for j,q in enumerate(row):
  q0=ctx.from_dict({m:c for m,c in q.to_dict().items()if not m[2]});D0=ctx.from_dict({m:c for m,c in D.to_dict().items()if not m[2]});expr=s.Poly(s.sympify(base['polynomial_kernel'][i][j],locals={'x':x,'y':y}),x,y,domain=s.QQ);b0=ctx.from_dict({(int(m[0]),int(m[1]),0):fmpq(str(c))for m,c in expr.terms()});assert q0==D0*b0
out={'status':'PASS_GLOBAL_FIRST_FORM_CANONICAL_KERNEL_RATIONAL_OPEN_CONSTRUCTION','projection':'b²+c²+x*a²+y*ac+t*bc','uniform_dependency':str(dep),'uniform_dependency_sha256':hashlib.sha256(dep.read_bytes()).hexdigest(),'source_t_pole_clear':pole,'compact_free_rows':free,'common_denominator':str(D),'denominator_origin_value':'1','kernel_numerator':[[str(q)for q in row]for row in K],'full12_free_row_identities':True,'all792_t0_uniform_kernel_identities':True,'source_identity':'Nfull = diag_Qframe(t^-1) N_vone(x/t,y/t,1/t,1/t), normalized by oldfree block; all fraction-free inverse products verified','nonzero_kernel_entries':sum(bool(q)for row in K for q in row),'max_numerator_degree':max(q.total_degree()for row in K for q in row),'max_terms':max(len(q.to_dict())for row in K for q in row),'seconds':time.monotonic()-st};Path('work/3474_first_form_global_canonical_kernel.json.gz').write_bytes(gzip.compress(json.dumps(out,default=int).encode()));print(out['status'],'den',D,'maxdegree',out['max_numerator_degree'],'nnz',out['nonzero_kernel_entries'],time.monotonic()-st,flush=True)
